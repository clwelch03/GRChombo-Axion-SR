/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef INITIALAXIONDATA_HPP_
#define INITIALAXIONDATA_HPP_

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "Potential.hpp"
#include "ScalarField.hpp"
#include "Tensor.hpp"
#include "UserVariables.hpp" //This files needs NUM_VARS - total no. components
#include "VarsTools.hpp"
#include "simd.hpp"

//! Sets the initial axion cloud as a SUPERPOSITION of the circular "gravitational
//! atom" eigenstates |n,l,m> = |2,1,1>, |3,2,2>, |4,3,3> on the Kerr background
//! (only phi, Pi are set here; the metric is set separately by KerrBH).
//!
//! These are the maximal-m (l=m=n-1) hydrogenic bound states -- exactly the modes
//! that superradiance populates fastest for each l. In the hydrogenic limit the
//! circular state is
//!     psi_{n,l,l} ~ r^l e^{-r/(n a0)} Y_ll ~ (x+iy)^l e^{-r/(n a0)},
//! with Bohr radius a0 = 1/(M mu^2) = M/alpha^2. Writing phi = Re[sum_l A_l psi_l]
//! gives a superposition of lumps, each rotating prograde at its own frequency
//!     E_nll = mu (1 - alpha^2 / (2 n^2)),  n = l+1,
//! so the total cloud beats/precesses at the mode difference frequencies -- the
//! multiply-occupied "gravitational molecule".
//!
//! GRChombo evolves d_t phi = lapse*Pi + beta^i d_i phi (ScalarField.impl.hpp),
//! so Pi = (d_t phi - beta^i d_i phi)/lapse. KerrBH lays down a PRECOLLAPSED
//! lapse (sqrt(chi), not 1) and the analytic Kerr shift (not 0), so the naive
//! Pi = d_t phi = sum_l A_l E_nll Im[psi_l] is wrong by ~20-26% over the cloud.
//! Each circular state has azimuthal number m = l, so d_phi psi_l = i l psi_l
//! and the correct per-mode factor is (E_nll + l*beta^phi)/lapse -- the
//! superradiance factor (E - m Omega) for that mode. See EigenmodeAxionData.
class InitialAxionData
{
  public:
    static const int NUM_MODES = 3; //!< l = 1,2,3  (|211>, |322>, |433>)

    //! Input params for the initial eigenmode cloud
    struct params_t
    {
        //! Per-mode amplitudes A_l for l = 1,2,3 (index 0->|211>, 1->|322>,
        //! 2->|433>). Set an entry to 0 to switch that cloud off.
        std::array<double, NUM_MODES> amplitudes;
        double scalar_mass; //!< Axion mass mu
        double bh_mass;     //!< Kerr BH mass M (sets Bohr radius and omega)
        std::array<double, CH_SPACEDIM>
            center; //!< Centre of the cloud / BH (defaults to grid centre)
    };

    //! The constructor: precompute the Bohr radius and per-mode frequencies
    InitialAxionData(const params_t a_params, const double a_dx)
        : m_dx(a_dx), m_params(a_params)
    {
        const double M = a_params.bh_mass;
        const double mu = a_params.scalar_mass;
        const double alpha = M * mu;    // M mu, gravitational fine-structure const
        m_a0 = 1.0 / (M * mu * mu);     // Bohr radius = M / alpha^2
        // Circular-state energies: n = l+1, omega_l = mu (1 - alpha^2 / 2 n^2)
        for (int l = 1; l <= NUM_MODES; ++l)
        {
            const double n = l + 1;
            m_omega[l - 1] = mu * (1.0 - alpha * alpha / (2.0 * n * n));
        }
    }

    //! Function to compute the value of the initial scalar vars on the grid
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        // where am I? (x varies within a SIMD pack; y,z are constant across it)
        Coordinates<data_t> coords(current_cell, m_dx, m_params.center);
        const data_t x = coords.x;
        const double y = coords.y;
        data_t r = coords.get_radius();

        data_t phi = 0.0;
        data_t Pi = 0.0;

        // Pi = (d_t phi - beta^i d_i phi)/lapse; KerrBH has already run over
        // this same data, so read its lapse and shift back here.
        const data_t lapse = current_cell.load_vars(c_lapse);
        const data_t shift_x = current_cell.load_vars(c_shift1);
        const data_t shift_y = current_cell.load_vars(c_shift2);

        // Kerr shift is purely azimuthal: beta^x = -beta^phi y,
        // beta^y = +beta^phi x, so beta^phi = (x beta^y - y beta^x)/rho^2. The
        // numerator vanishes with rho on the z axis, so the epsilon (which just
        // keeps this branch-free under SIMD) gives beta_phi -> 0 there.
        const data_t rho2 = x * x + y * y;
        const data_t beta_phi = (x * shift_y - y * shift_x) / (rho2 + 1e-30);

        // Accumulate the three circular modes. For (x+iy)^l:
        //   l=1: Re = x,            Im = y
        //   l=2: Re = x^2 - y^2,    Im = 2 x y
        //   l=3: Re = x^3 - 3 x y^2, Im = 3 x^2 y - y^3
        for (int l = 1; l <= NUM_MODES; ++l)
        {
            const double A = m_params.amplitudes[l - 1];
            if (A == 0.0)
                continue;

            const double n = l + 1;
            const data_t envelope = A * exp(-r / (n * m_a0));

            data_t re, im;
            if (l == 1)
            {
                re = x;
                im = y;
            }
            else if (l == 2)
            {
                re = x * x - y * y;
                im = 2.0 * x * y;
            }
            else // l == 3
            {
                re = x * x * x - 3.0 * x * y * y;
                im = 3.0 * x * x * y - y * y * y;
            }

            phi += envelope * re;
            // d_t phi_l = E_nll * envelope * im and d_phi phi_l = -l * envelope
            // * im (azimuthal number m = l), so the bracket is (E_nll - l*w_drag).
            Pi += (m_omega[l - 1] + l * beta_phi) * envelope * im / lapse;
        }

        ScalarField<Potential>::Vars<data_t> scalar_vars;
        scalar_vars.phi = phi;
        scalar_vars.Pi = Pi;

        // store only the scalar field vars; the metric is set by KerrBH
        current_cell.store_vars(scalar_vars);
    }

  protected:
    const double m_dx;
    const params_t m_params; //!< The matter initial condition params
    double m_a0;             //!< Bohr radius a0 = 1/(M mu^2)
    std::array<double, NUM_MODES> m_omega; //!< Per-mode frequencies E_nll
};

#endif /* INITIALAXIONDATA_HPP_ */
