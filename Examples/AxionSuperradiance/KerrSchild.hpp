/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef KERRSCHILD_HPP_
#define KERRSCHILD_HPP_

#include "ADMConformalVars.hpp"
#include "Cell.hpp"
#include "Coordinates.hpp"
#include "DimensionDefinitions.hpp"
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"
#include "UserVariables.hpp" // needs NUM_VARS
#include "VarsTools.hpp"
#include "simd.hpp"

//! Ingoing Kerr-Schild initial data on a HORIZON-PENETRATING slice.
//!
//! Unlike KerrBH (semi-isotropic Boyer-Lindquist, horizon-AVOIDING: analytic
//! lapse sqrt(Delta Sigma/AA) -> 0 at the horizon), this class lays down the
//! Kerr metric in ingoing Kerr-Schild form, where the lapse alpha = 1/sqrt(1+2H)
//! stays FINITE and positive through the horizon. That is the slice on which a
//! regular quasi-bound-state seed with finite Pi = n^mu d_mu phi exists (on the
//! BL slice the exact Pi diverges at Delta = 0). Used here for the frozen-metric
//! (evolve_metric = 0) horizon-flux test of Gamma_nlm.
//!
//! Formulas (Cartesian, spin along z): analytic ingoing Kerr-Schild
//!     gamma_ij = delta_ij + 2 H l_i l_j,   alpha = 1/sqrt(1 + 2H),
//!     beta^i   = gamma^{ij} 2 H l_j,
//!     2 alpha K_ij = D_i beta_j + D_j beta_i   (stationary; d_t gamma = 0),
//! with H = M r^3/(r^4 + a^2 z^2), the KS spheroidal radius r solving
//! r^4 - (R^2 - a^2) r^2 - a^2 z^2 = 0, and null vector
//! l_i = ((r x + a y)/(r^2+a^2), (r y - a x)/(r^2+a^2), z/r).
//! Adapted from GRTLCollaboration/GRDzhadzha Source/Background/KerrSchild.hpp,
//! then run through the same ADM->BSSN conversion tail as KerrBH.impl.hpp.
//!
//! Spin is assumed along z (spin_direction ignored); all AxionSuperradiance runs
//! use a = a z_hat, so the rotation machinery of KerrBH is not needed.
class KerrSchild
{
    template <class data_t>
    using Vars = ADMConformalVars::VarsWithGauge<data_t>;

  public:
    struct params_t
    {
        double mass;                            //!< Kerr BH mass M
        std::array<double, CH_SPACEDIM> center; //!< centre of the BH
        double spin;                            //!< spin a = J/M (along z)
    };

  protected:
    double m_dx;
    params_t m_params;

  public:
    KerrSchild(params_t a_params, double a_dx) : m_dx(a_dx), m_params(a_params)
    {
        if (std::abs(m_params.spin) > m_params.mass)
            MayDay::Error("KerrSchild: spin must satisfy |a| <= M");
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const;

  protected:
    //! Analytic spatial derivatives d_k H and d_k l_i (last index is the
    //! derivative index), plus d_k l_t = 0. Needed for K_ij.
    template <class data_t>
    void get_KS_derivs(Tensor<1, data_t> &dHdx, Tensor<2, data_t> &dldx,
                       Tensor<1, data_t> &dltdx, const data_t &H,
                       const Coordinates<data_t> &coords) const;
};

#include "KerrSchild.impl.hpp"

#endif /* KERRSCHILD_HPP_ */
