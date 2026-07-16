/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef INITIALSCALARDATA_HPP_
#define INITIALSCALARDATA_HPP_

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "Potential.hpp"
#include "ScalarField.hpp"
#include "Tensor.hpp"
#include "UserVariables.hpp" //This files needs NUM_VARS - total no. components
#include "VarsTools.hpp"
#include "simd.hpp"

//! Sets an initial scalar (axion) cloud around the *binary* centre of mass as a
//! spherically-symmetric ("monopole") overdensity of scale r_phi = M/alpha^2 =
//! 1/(M mu^2) -- the "gravitational molecule" that forms around a BH binary in
//! arXiv:2510.17967. Only phi, Pi are set here; the metric is set separately by
//! the two-puncture (or BinaryBH) initial data.
//!
//! Profile: phi = A exp(-r / r_phi), Pi = 0 (a momentarily-static cloud that
//! then oscillates at ~mu). This is a dilute superposition -- it does NOT solve
//! the coupled Hamiltonian/momentum constraints, so it introduces a small
//! initial constraint violation that relaxes as the cloud settles (the paper
//! notes the overdensity forms "in just a couple of orbits"). Set amplitude = 0
//! to recover a pure vacuum BBH (constraint-clean) for smoke tests.
class InitialScalarData
{
  public:
    //! Input params for the initial cloud
    struct params_t
    {
        double amplitude;   //!< Overall amplitude A of the cloud
        double scalar_mass; //!< Axion mass mu
        double bh_mass;     //!< Total binary mass M (sets the cloud radius)
        std::array<double, CH_SPACEDIM>
            center; //!< Centre of the cloud (binary COM; defaults to grid centre)
    };

    //! The constructor: precompute the cloud radius r_phi = 1/(M mu^2)
    InitialScalarData(const params_t a_params, const double a_dx)
        : m_dx(a_dx), m_params(a_params)
    {
        const double M = a_params.bh_mass;
        const double mu = a_params.scalar_mass;
        m_r_phi = 1.0 / (M * mu * mu); // = M / alpha^2 with alpha = M mu
    }

    //! Function to compute the value of the initial scalar vars on the grid
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        Coordinates<data_t> coords(current_cell, m_dx, m_params.center);
        data_t r = coords.get_radius();

        // monopole overdensity: phi = A exp(-r / r_phi), momentarily static
        ScalarField<Potential>::Vars<data_t> scalar_vars;
        scalar_vars.phi = m_params.amplitude * exp(-r / m_r_phi);
        scalar_vars.Pi = 0.0;

        // store only the scalar field vars; the metric is set by the BBH ID
        current_cell.store_vars(scalar_vars);
    }

  protected:
    const double m_dx;
    const params_t m_params; //!< The matter initial condition params
    double m_r_phi;          //!< Cloud radius r_phi = 1/(M mu^2) = M/alpha^2
};

#endif /* INITIALSCALARDATA_HPP_ */
