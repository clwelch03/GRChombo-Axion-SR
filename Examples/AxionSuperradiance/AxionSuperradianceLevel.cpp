/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// General includes common to most GR problems
#include "AxionSuperradianceLevel.hpp"
#include "AMRReductions.hpp"
#include "BoxLoops.hpp"
#include "CustomExtraction.hpp"
#include "NanCheck.hpp"
#include "PositiveChiAndAlpha.hpp"
#include "SixthOrderDerivatives.hpp"
#include "TraceARemoval.hpp"

// For RHS update
#include "MatterCCZ4RHS.hpp"

// For constraints calculation
#include "NewMatterConstraints.hpp"

// For tag cells
#include "FixedGridsTaggingCriterion.hpp"

// Problem specific includes
#include "CloudEnergyDiagnostics.hpp"
#include "ComputePack.hpp"
#include "EigenmodeAxionData.hpp"
#include "FluxExtraction.hpp"
#include "GammaCalculator.hpp"
#include "InitialAxionData.hpp"
#include "KerrBH.hpp"
#include "KerrSchild.hpp"
#include "Potential.hpp"
#include "ScalarField.hpp"
#include "ScalarFieldProbe.hpp"
#include "SetValue.hpp"

// Things to do at each advance step, after the RK4 is calculated
void AxionSuperradianceLevel::specificAdvance()
{
    // Enforce trace free A_ij and positive chi and alpha
    BoxLoops::loop(
        make_compute_pack(TraceARemoval(),
                          PositiveChiAndAlpha(m_p.min_chi, m_p.min_lapse)),
        m_state_new, m_state_new, INCLUDE_GHOST_CELLS);

    // Check for nan's
    if (m_p.nan_check)
        BoxLoops::loop(
            NanCheck(m_dx, m_p.center, "NaNCheck in specific Advance"),
            m_state_new, m_state_new, EXCLUDE_GHOST_CELLS, disable_simd());
}

// Initial data for field and metric variables
void AxionSuperradianceLevel::initialData()
{
    CH_TIME("ScalarFieldLevel::initialData");
    if (m_verbosity)
        pout() << "ScalarFieldLevel::initialData " << m_level << endl;

    // Set everything to zero, then lay a Kerr BH metric and the axion cloud on
    // top. KerrBH fills only the metric vars (chi, h_ij, K, lapse, shift); the
    // scalar seed fills only the scalar field (phi, Pi) -- disjoint variables.
    if (m_p.use_eigenmode_seed)
    {
        // The eigenmode seed interpolates a tabulated R(r), which needs per-cell
        // integer indexing and so cannot use SIMD. Lay the metric first (SIMD),
        // then overwrite phi, Pi from the eigenfunction table (no SIMD). The
        // metric is either semi-isotropic BL (KerrBH) or horizon-penetrating
        // ingoing Kerr-Schild (KerrSchild), per use_kerr_schild.
        if (m_p.use_kerr_schild)
            BoxLoops::loop(make_compute_pack(
                               SetValue(0.),
                               KerrSchild(m_p.kerr_schild_params, m_dx)),
                           m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
        else
            BoxLoops::loop(
                make_compute_pack(SetValue(0.), KerrBH(m_p.kerr_params, m_dx)),
                m_state_new, m_state_new, INCLUDE_GHOST_CELLS);

        EigenmodeAxionData eigenmode_data(m_p.eigenmode_params, m_dx);
        // Guard against a table generated for a different (alpha, a): the
        // physics would be silently wrong.
        const double alpha = m_p.kerr_params.mass * m_p.potential_params.scalar_mass;
        if (std::abs(eigenmode_data.table_alpha() - alpha) > 1e-6 ||
            std::abs(eigenmode_data.table_spin() - m_p.kerr_params.spin) > 1e-6)
        {
            MayDay::Error("Eigenmode table (alpha, a) does not match the run's "
                          "scalar_mass*kerr_mass and kerr_spin");
        }
        BoxLoops::loop(eigenmode_data, m_state_new, m_state_new,
                       INCLUDE_GHOST_CELLS, disable_simd());
    }
    else
    {
        // Hydrogenic seed: disjoint vars from the metric, so one SIMD pack.
        // (amplitude 0 => matter-free, used for the KS constraint validation.)
        InitialAxionData initial_data(m_p.initial_params, m_dx);
        if (m_p.use_kerr_schild)
            BoxLoops::loop(
                make_compute_pack(SetValue(0.),
                                  KerrSchild(m_p.kerr_schild_params, m_dx),
                                  initial_data),
                m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
        else
            BoxLoops::loop(make_compute_pack(SetValue(0.),
                                             KerrBH(m_p.kerr_params, m_dx),
                                             initial_data),
                           m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
    }

    // Not required as conformally flat, but fill Gamma^i to be sure
    fillAllGhosts();
    BoxLoops::loop(GammaCalculator(m_dx), m_state_new, m_state_new,
                   EXCLUDE_GHOST_CELLS);
}

// Things to do when restarting from a checkpoint, including
// restart from the initial condition solver output
void AxionSuperradianceLevel::postRestart()
{
    // On restart calculate the constraints on every level
    fillAllGhosts();
    Potential potential(m_p.potential_params);
    ScalarFieldWithPotential scalar_field(potential);
    BoxLoops::loop(
        MatterConstraints<ScalarFieldWithPotential>(
            scalar_field, m_dx, m_p.G_Newton, c_Ham, Interval(c_Mom, c_Mom)),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);

    // Use AMR Interpolator and do lineout data extraction
    // pass the boundary params so that we can use symmetries
    AMRInterpolator<Lagrange<2>> interpolator(
        m_gr_amr, m_p.origin, m_p.dx, m_p.boundary_params, m_p.verbosity);

    // this should fill all ghosts including the boundary ones according
    // to the conditions set in params.txt
    interpolator.refresh();

    // restart works from level 0 to highest level, so want this to happen last
    // on finest level
    int write_out_level = m_p.max_level;
    if (m_level == write_out_level)
    {
        // AMRReductions for diagnostic variables
        AMRReductions<VariableType::diagnostic> amr_reductions_diagnostic(
            m_gr_amr);
        double L2_Ham = amr_reductions_diagnostic.norm(c_Ham);
        double L2_Mom = amr_reductions_diagnostic.norm(c_Mom);

        // only on rank zero write out the result
        if (procID() == 0)
        {
            pout() << "The initial norm of the constraint vars on restart is "
                   << L2_Ham << " for the Hamiltonian constraint and " << L2_Mom
                   << " for the momentum constraints" << endl;
        }

        // set up the query and execute it
        int num_points = 3 * m_p.ivN[0];
        CustomExtraction constraint_extraction(c_Ham, c_Mom, num_points, m_p.L,
                                               m_p.center, m_dt, m_time);
        constraint_extraction.execute_query(
            &interpolator, m_p.data_path + "constraint_lineout");
    }
}

#ifdef CH_USE_HDF5
// Things to do before outputting a checkpoint file
void AxionSuperradianceLevel::prePlotLevel()
{
    fillAllGhosts();
    Potential potential(m_p.potential_params);
    ScalarFieldWithPotential scalar_field(potential);
    BoxLoops::loop(
        MatterConstraints<ScalarFieldWithPotential>(
            scalar_field, m_dx, m_p.G_Newton, c_Ham, Interval(c_Mom, c_Mom)),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}
#endif

// Things to do in RHS update, at each RK4 step
void AxionSuperradianceLevel::specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                       const double a_time)
{
    // Enforce trace free A_ij and positive chi and alpha
    BoxLoops::loop(
        make_compute_pack(TraceARemoval(),
                          PositiveChiAndAlpha(m_p.min_chi, m_p.min_lapse)),
        a_soln, a_soln, INCLUDE_GHOST_CELLS);

    // Calculate MatterCCZ4 right hand side with matter_t = ScalarField
    Potential potential(m_p.potential_params);
    ScalarFieldWithPotential scalar_field(potential);
    if (m_p.max_spatial_derivative_order == 4)
    {
        MatterCCZ4RHS<ScalarFieldWithPotential, MovingPunctureGauge,
                      FourthOrderDerivatives>
            my_ccz4_matter(scalar_field, m_p.ccz4_params, m_dx, m_p.sigma,
                           m_p.formulation, m_p.G_Newton);
        BoxLoops::loop(my_ccz4_matter, a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
    }
    else if (m_p.max_spatial_derivative_order == 6)
    {
        MatterCCZ4RHS<ScalarFieldWithPotential, MovingPunctureGauge,
                      SixthOrderDerivatives>
            my_ccz4_matter(scalar_field, m_p.ccz4_params, m_dx, m_p.sigma,
                           m_p.formulation, m_p.G_Newton);
        BoxLoops::loop(my_ccz4_matter, a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
    }

    // Fixed-background: freeze the metric+gauge by zeroing the RHS of all CCZ4
    // vars, so only phi, Pi evolve on the initial analytic Kerr slice. The
    // matter RHS above already used the (frozen) metric correctly.
    if (!m_p.evolve_metric)
        BoxLoops::loop(SetValue(0.0, Interval(0, NUM_CCZ4_VARS - 1)), a_rhs,
                       a_rhs, EXCLUDE_GHOST_CELLS);
}

// Things to do at ODE update, after soln + rhs
void AxionSuperradianceLevel::specificUpdateODE(GRLevelData &a_soln,
                                         const GRLevelData &a_rhs, Real a_dt)
{
    // Enforce trace free A_ij
    BoxLoops::loop(TraceARemoval(), a_soln, a_soln, INCLUDE_GHOST_CELLS);
}

void AxionSuperradianceLevel::preTagCells()
{
    // we don't need any ghosts filled for the fixed grids tagging criterion
    // used here so don't fill any
}

void AxionSuperradianceLevel::computeTaggingCriterion(
    FArrayBox &tagging_criterion, const FArrayBox &current_state,
    const FArrayBox &current_state_diagnostics)
{
    // If using symmetry of the box, adjust physical length
    int symmetry = 1;
    BoxLoops::loop(
        FixedGridsTaggingCriterion(m_dx, m_level, m_p.L / symmetry, m_p.center),
        current_state, tagging_criterion);
}

void AxionSuperradianceLevel::specificPostTimeStep()
{
#ifdef USE_AHFINDER
    if (m_p.AH_activate && m_level == m_p.AH_params.level_to_run)
        m_bh_amr.m_ah_finder.solve(m_dt, m_time, m_restart_time);
#endif

    // Cloud energy + horizon flux for the superradiant growth rate:
    // Gamma_nlm = F(r_inner) / (2 E_cloud). E_cloud integrates c_rhoE over the
    // shell between the innermost and outermost extraction radii; F comes
    // from FluxExtraction on each sphere. Energy balance check:
    // dE/dt = F(r_in) - F(r_out).
    if (m_p.activate_extraction == 1)
    {
        int min_level = m_p.extraction_params.min_extraction_level();
        bool calculate_diagnostics = at_level_timestep_multiple(min_level);
        if (calculate_diagnostics)
        {
            fillAllGhosts();
            Potential potential(m_p.potential_params);
            ScalarFieldWithPotential scalar_field(potential);
            const double r_in = m_p.extraction_params.extraction_radii[0];
            const double r_out =
                m_p.extraction_params.extraction_radii
                    [m_p.extraction_params.num_extraction_radii - 1];
            BoxLoops::loop(CloudEnergyDiagnostics<ScalarFieldWithPotential>(
                               scalar_field, m_dx, m_p.center, r_in, r_out),
                           m_state_new, m_state_diagnostics,
                           EXCLUDE_GHOST_CELLS);

            if (m_level == min_level)
            {
                CH_TIME("FluxExtraction");
                bool fill_ghosts = false;
                m_gr_amr.m_interpolator->refresh(fill_ghosts);
                m_gr_amr.fill_multilevel_ghosts(VariableType::diagnostic,
                                                Interval(c_fluxE, c_fluxE),
                                                min_level);
                FluxExtraction flux_extraction(m_p.extraction_params, m_dt,
                                               m_time, (m_time == 0.),
                                               m_restart_time);
                // NB write_integrals prepends m_params.data_path itself —
                // pass the bare filename or the path doubles up
                flux_extraction.execute_query(m_gr_amr.m_interpolator, "flux");
            }

            if (m_level == 0)
            {
                AMRReductions<VariableType::diagnostic> amr_reductions(
                    m_gr_amr);
                double E_cloud = amr_reductions.sum(c_rhoE);
                SmallDataIO efile(m_p.data_path + "cloud_energy", m_dt, m_time,
                                  m_restart_time, SmallDataIO::APPEND,
                                  (m_time == 0.));
                if (m_time == 0.)
                    efile.write_header_line({"E_cloud"});
                efile.write_time_data_line({E_cloud});
            }
        }
    }

    // Record phi(t), Pi(t) at a fixed probe point once per coarse step, so we
    // can extract the cloud oscillation frequency E_nlm offline.
    if (m_level == 0)
    {
        fillAllGhosts();
        m_gr_amr.m_interpolator->refresh();
        ScalarFieldProbe probe(m_p.probe_point, m_dt, m_time, m_restart_time);
        probe.execute_query(m_gr_amr.m_interpolator,
                            m_p.data_path + "phi_probe");
    }
}
