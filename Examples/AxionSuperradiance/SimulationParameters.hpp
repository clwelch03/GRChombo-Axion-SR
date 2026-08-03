/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

// General includes
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"

// Problem specific includes:
#include "EigenmodeAxionData.hpp"
#include "InitialAxionData.hpp"
#include "KerrBH.hpp"
#include "KerrSchild.hpp"
#include "Potential.hpp"

class SimulationParameters : public SimulationParametersBase
{
  public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        // read the problem specific params
        read_params(pp);
        check_params();
    }

    void read_params(GRParmParse &pp)
    {
        pp.load("G_Newton", G_Newton, 1.0);

        // Fixed-background switch: if false, freeze the metric+gauge at the
        // initial analytic Kerr values and evolve ONLY the scalar (phi, Pi).
        // Isolates the scalar mode from moving-puncture gauge dynamics, geometry
        // drift and backreaction -> a clean test of E_nlm vs Leaver.
        pp.load("evolve_metric", evolve_metric, true);

        // Kerr BH background
        pp.load("kerr_mass", kerr_params.mass, 1.0);
        pp.load("kerr_spin", kerr_params.spin, 0.0);
        pp.load("kerr_center", kerr_params.center, center);
        pp.load("kerr_spin_direction", kerr_params.spin_direction,
                {0., 0., 1.});

        // Horizon-penetrating slice: lay the metric in ingoing Kerr-Schild
        // (finite lapse through the horizon) instead of semi-isotropic BL.
        // Only the metric class changes; M, a, centre are shared with KerrBH.
        pp.load("use_kerr_schild", use_kerr_schild, false);
        kerr_schild_params.mass = kerr_params.mass;
        kerr_schild_params.spin = kerr_params.spin;
        kerr_schild_params.center = kerr_params.center;

        // Axion potential
        pp.load("scalar_mass", potential_params.scalar_mass, 0.1);

        // Initial scalar (axion) eigenmode cloud: superposition of the circular
        // states |211>, |322>, |433>. mu and M are taken from the potential and
        // Kerr params so they are specified only once. The legacy name
        // scalar_amplitude sets the |211> amplitude; the higher modes default to
        // zero (single-mode) unless explicitly given.
        initial_params.center = center; // read in SimulationParametersBase
        double amp211, amp322, amp433;
        pp.load("scalar_amplitude", amp211, 0.1);
        pp.load("scalar_amplitude_211", amp211, amp211);
        pp.load("scalar_amplitude_322", amp322, 0.0);
        pp.load("scalar_amplitude_433", amp433, 0.0);
        initial_params.amplitudes = {amp211, amp322, amp433};
        initial_params.scalar_mass = potential_params.scalar_mass; // mu
        initial_params.bh_mass = kerr_params.mass;                 // M

        // Eigenmode seed: replace the hydrogenic |211> radial profile with the
        // TRUE complex Leaver eigenfunction R(r) tabulated by
        // linear_rates/leaver_eigenfunction.py --dump-table. Removes the ~1%
        // contamination that beats (E_nlm) and is BH-absorbed (Gamma_nlm).
        pp.load("use_eigenmode_seed", use_eigenmode_seed, false);
        eigenmode_params.amplitude = amp211;         // overall |211> amplitude
        eigenmode_params.bh_mass = kerr_params.mass; // M
        eigenmode_params.kerr_spin = kerr_params.spin; // a (radius map)
        eigenmode_params.center = center;
        // KS table + KS radius map + finite-lapse Pi divisor, when on the
        // horizon-penetrating slice.
        eigenmode_params.kerr_schild = use_kerr_schild;
        if (use_eigenmode_seed)
            pp.load("eigenmode_table_file", eigenmode_params.table_file);

        // Probe point for the phi(t) time series. Defaults to ~2 a0 out along x
        // from the centre, near the peak of phi ~ x exp(-r/2 a0).
        double a0 = 1.0 / (kerr_params.mass * potential_params.scalar_mass *
                           potential_params.scalar_mass);
        std::array<double, CH_SPACEDIM> default_probe = center;
        default_probe[0] += 2.0 * a0;
        pp.load("probe_point", probe_point, default_probe);

#ifdef USE_AHFINDER
        pp.load("AH_initial_guess", AH_initial_guess, 0.5 * kerr_params.mass);
#endif
    }

    void check_params()
    {
        warn_parameter("scalar_mass", potential_params.scalar_mass,
                       potential_params.scalar_mass <
                           0.2 / coarsest_dx / dt_multiplier,
                       "oscillations of scalar field do not appear to be "
                       "resolved on coarsest level");
        warn_parameter("kerr_mass", kerr_params.mass, kerr_params.mass >= 0.0,
                       "should be >= 0.0");
        check_parameter("kerr_spin", kerr_params.spin,
                        std::abs(kerr_params.spin) <= kerr_params.mass,
                        "must satisfy |a| <= M = " +
                            std::to_string(kerr_params.mass));
        // Each circular cloud |n,l,l> peaks near n^2 a0 (a0 = 1/(M mu^2)); the
        // largest occupied mode sets the required domain. Warn if it does not
        // fit comfortably inside the (half) domain.
        double a0 = 1.0 / (kerr_params.mass * potential_params.scalar_mass *
                           potential_params.scalar_mass);
        int nmax = 0;
        if (initial_params.amplitudes[0] != 0.0)
            nmax = 2;
        if (initial_params.amplitudes[1] != 0.0)
            nmax = 3;
        if (initial_params.amplitudes[2] != 0.0)
            nmax = 4;
        double r_peak = nmax * nmax * a0;
        warn_parameter("scalar_mass", potential_params.scalar_mass,
                       r_peak < 0.4 * L,
                       "largest cloud radius ~n^2 a0 may be too large for the "
                       "domain L");
    }

    // Initial data for matter, potential and the Kerr BH background
    double G_Newton;
    bool evolve_metric; //!< false -> fixed analytic-Kerr background (scalar only)
    InitialAxionData::params_t initial_params;
    EigenmodeAxionData::params_t eigenmode_params;
    bool use_eigenmode_seed; //!< true -> seed the true Leaver eigenfunction
    Potential::params_t potential_params;
    KerrBH::params_t kerr_params;
    bool use_kerr_schild; //!< true -> ingoing Kerr-Schild (horizon-penetrating)
    KerrSchild::params_t kerr_schild_params;
    std::array<double, CH_SPACEDIM> probe_point; //!< phi(t) time-series probe

#ifdef USE_AHFINDER
    double AH_initial_guess;
#endif
};

#endif /* SIMULATIONPARAMETERS_HPP_ */
