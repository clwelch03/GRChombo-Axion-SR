/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CLOUDENERGYDIAGNOSTICS_HPP_
#define CLOUDENERGYDIAGNOSTICS_HPP_

#include "CCZ4Geometry.hpp"
#include "Cell.hpp"
#include "Coordinates.hpp"
#include "DiagnosticVariables.hpp"
#include "FourthOrderDerivatives.hpp"
#include "MatterCCZ4.hpp"
#include "Tensor.hpp"
#include "UserVariables.hpp"
#include "VarsTools.hpp"
#include "simd.hpp"

//! Conserved (Killing-time) energy density and radial energy flux of the
//! matter, for superradiant growth-rate extraction: Gamma_nlm = F_H / (2 E_cloud).
//!
//! With xi = d/dt and J^mu = -T^mu_nu xi^nu (conserved while the metric is
//! stationary -- true here up to gauge settling), in ADM variables:
//!
//!   E    = int  sqrt(gamma) (alpha rho - beta^i S_i) d^3x          -> c_rhoE
//!   F(r) = oint alpha sqrt(gamma) (-T^i_t) shat_i  r^2 dOmega      -> c_fluxE
//!
//! where  -T^i_t = alpha S^i - beta^i rho + beta^i (beta^j S_j)/alpha
//!                 - gamma^{ij} beta^k S_{jk},
//! (rho, S_i, S_ij) is the ADM matter decomposition from compute_emtensor,
//! sqrt(gamma) = chi^{-3/2}, and shat is the coordinate radial unit vector.
//! The stored c_fluxE carries ALL metric factors: SphericalExtraction's
//! area element supplies the flat r^2 sin(theta), nothing else.
//!
//! c_rhoE is zeroed outside the shell [r_min, r_max]. This (a) excises the
//! puncture, where chi^{-3/2} diverges and the interior energy is gauge junk,
//! and (b) makes the shell energy balance exact and testable:
//!     dE/dt = F(r_min) - F(r_max).
template <class matter_t> class CloudEnergyDiagnostics
{
  public:
    template <class data_t>
    using Vars = typename MatterCCZ4<matter_t>::template Vars<data_t>;

    CloudEnergyDiagnostics(const matter_t &a_matter, const double a_dx,
                           const std::array<double, CH_SPACEDIM> &a_center,
                           const double a_r_min, const double a_r_max)
        : m_matter(a_matter), m_deriv(a_dx), m_dx(a_dx), m_center(a_center),
          m_r_min(a_r_min), m_r_max(a_r_max)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const auto vars = current_cell.template load_vars<Vars>();
        const auto d1 = m_deriv.template diff1<Vars>(current_cell);

        using namespace TensorAlgebra;
        const auto h_UU = compute_inverse_sym(vars.h);
        const auto chris = compute_christoffel(d1.h, h_UU);
        const auto emt = m_matter.compute_emtensor(vars, d1, h_UU, chris.ULL);

        const data_t sqrt_gamma = pow(vars.chi, -1.5);

        // beta^i S_i
        data_t beta_S = 0.0;
        FOR(i) { beta_S += vars.shift[i] * emt.Si[i]; }

        // conserved energy density, zeroed outside the shell [r_min, r_max]
        data_t rhoE = sqrt_gamma * (vars.lapse * emt.rho - beta_S);
        Coordinates<data_t> coords(current_cell, m_dx, m_center);
        const data_t r = coords.get_radius();
        rhoE = simd_conditional(simd_compare_lt(r, m_r_min), 0.0, rhoE);
        rhoE = simd_conditional(simd_compare_lt(m_r_max, r), 0.0, rhoE);

        // S^i = gamma^{ij} S_j = chi h^{ij} S_j and
        // W^i = gamma^{ij} beta^k S_{jk}
        Tensor<1, data_t> S_U, W_U;
        FOR(i)
        {
            S_U[i] = 0.0;
            W_U[i] = 0.0;
            FOR(j)
            {
                S_U[i] += vars.chi * h_UU[i][j] * emt.Si[j];
                FOR(k)
                {
                    W_U[i] +=
                        vars.chi * h_UU[i][j] * vars.shift[k] * emt.Sij[j][k];
                }
            }
        }

        // coordinate radial unit vector
        Tensor<1, data_t> xhat;
        xhat[0] = coords.x / r;
        xhat[1] = coords.y / r;
        xhat[2] = coords.z / r;

        // alpha sqrt(gamma) (-T^i_t) shat_i
        data_t flux = 0.0;
        FOR(i)
        {
            flux += xhat[i] * (vars.lapse * S_U[i] - vars.shift[i] * emt.rho +
                               vars.shift[i] * beta_S / vars.lapse - W_U[i]);
        }
        const data_t fluxE = vars.lapse * sqrt_gamma * flux;

        current_cell.store_vars(rhoE, c_rhoE);
        current_cell.store_vars(fluxE, c_fluxE);
    }

  protected:
    const matter_t &m_matter;
    FourthOrderDerivatives m_deriv;
    const double m_dx;
    const std::array<double, CH_SPACEDIM> m_center;
    const double m_r_min, m_r_max;
};

#endif /* CLOUDENERGYDIAGNOSTICS_HPP_ */
