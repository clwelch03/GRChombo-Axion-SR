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

//! Sets the initial axion cloud as the n=2, l=m=1 "gravitational atom"
//! eigenmode on the Kerr background (only phi, Pi are set here; the metric is
//! set separately by KerrBH).
//!
//! In the hydrogenic limit the bound state is psi ~ R_21(r) Y_11 ~ (x+iy)
//! exp(-r/2 a0), with Bohr radius a0 = 1/(M mu^2). Writing phi = Re[psi] and
//! (far from the BH, where alpha->1, beta->0) Pi = omega Im[psi] gives a lump
//! rotating prograde at angular speed omega = mu (1 - alpha^2/8).
class InitialAxionData
{
  public:
    //! Input params for the initial eigenmode cloud
    struct params_t
    {
        double amplitude;   //!< Overall amplitude A of the mode
        double scalar_mass; //!< Axion mass mu
        double bh_mass;     //!< Kerr BH mass M (sets Bohr radius and omega)
        std::array<double, CH_SPACEDIM>
            center; //!< Centre of the cloud / BH (defaults to grid centre)
    };

    //! The constructor: precompute the Bohr radius and mode frequency
    InitialAxionData(const params_t a_params, const double a_dx)
        : m_dx(a_dx), m_params(a_params)
    {
        const double M = a_params.bh_mass;
        const double mu = a_params.scalar_mass;
        const double alpha = M * mu;                // M mu, fine-structure const
        m_a0 = 1.0 / (M * mu * mu);                 // Bohr radius = M / alpha^2
        m_omega = mu * (1.0 - alpha * alpha / 8.0); // n=2 binding shift
    }

    //! Function to compute the value of the initial scalar vars on the grid
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        // where am I?
        Coordinates<data_t> coords(current_cell, m_dx, m_params.center);
        const data_t x = coords.x;
        const double y = coords.y;
        data_t r = coords.get_radius();

        // n=2, l=m=1 eigenmode: phi = A x e^{-r/2a0}, Pi = A omega y e^{-r/2a0}
        data_t envelope = m_params.amplitude * exp(-r / (2.0 * m_a0));

        ScalarField<Potential>::Vars<data_t> scalar_vars;
        scalar_vars.phi = envelope * x;
        scalar_vars.Pi = m_omega * envelope * y;

        // store only the scalar field vars; the metric is set by KerrBH
        current_cell.store_vars(scalar_vars);
    }

  protected:
    const double m_dx;
    const params_t m_params; //!< The matter initial condition params
    double m_a0;             //!< Bohr radius a0 = 1/(M mu^2)
    double m_omega;          //!< Mode frequency omega = mu (1 - alpha^2/8)
};

#endif /* INITIALAXIONDATA_HPP_ */
