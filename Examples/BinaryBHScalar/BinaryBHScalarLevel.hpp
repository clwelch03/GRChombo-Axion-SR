/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BINARYBHSCALARLEVEL_HPP_
#define BINARYBHSCALARLEVEL_HPP_

#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"
// TPAMR.hpp includes BHAMR.hpp
#include "TPAMR.hpp"
// Problem specific includes
#include "Potential.hpp"
#include "ScalarField.hpp"

//! A binary black hole inspiral evolving *inside* a real scalar (axion) cloud.
/*!
    Combines the two-puncture BBH initial data, puncture tracking and Weyl4 GW
    extraction of Examples/BinaryBH with the full nonlinear scalar-field matter
    (MatterCCZ4 + ScalarField) of Examples/AxionSuperradiance. Reproduces the NR
    setup of arXiv:2510.17967 (BBH-in-scalar). Set scalar_amplitude = 0 for a
    pure vacuum BBH. \sa MatterCCZ4RHS(), ScalarField(), PunctureTracker(),
    Weyl4()
*/
class BinaryBHScalarLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<BinaryBHScalarLevel>;
    // Inherit the constructors from GRAMRLevel
    using GRAMRLevel::GRAMRLevel;

    BHAMR &m_bh_amr = dynamic_cast<BHAMR &>(m_gr_amr);
#ifdef USE_TWOPUNCTURES
    TPAMR &m_tp_amr = dynamic_cast<TPAMR &>(m_gr_amr);
#endif /* USE_TWOPUNCTURES */

    // Typedef for scalar field
    typedef ScalarField<Potential> ScalarFieldWithPotential;

    //! Things to do at the end of the advance step, after RK4 calculation
    virtual void specificAdvance() override;

    //! Initialize data for the field and metric variables
    virtual void initialData() override;

    //! Calculation of the right hand side for the time stepping
    virtual void specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                 const double a_time) override;

    //! Things to do after dt*rhs has been added to the solution
    virtual void specificUpdateODE(GRLevelData &a_soln,
                                   const GRLevelData &a_rhs,
                                   Real a_dt) override;

    /// Things to do before tagging cells (i.e. filling ghosts)
    virtual void preTagCells() override;

    //! Tell Chombo how to tag cells for regridding
    virtual void computeTaggingCriterion(
        FArrayBox &tagging_criterion, const FArrayBox &current_state,
        const FArrayBox &current_state_diagnostics) override;

    //! to do post each time step on every level
    virtual void specificPostTimeStep() override;

#ifdef CH_USE_HDF5
    //! routines to do before outputting plot file
    virtual void prePlotLevel() override;
#endif
};

#endif /* BINARYBHSCALARLEVEL_HPP_ */
