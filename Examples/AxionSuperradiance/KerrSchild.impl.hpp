/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#if !defined(KERRSCHILD_HPP_)
#error "This file should only be included through KerrSchild.hpp"
#endif

#ifndef KERRSCHILD_IMPL_HPP_
#define KERRSCHILD_IMPL_HPP_

#include "DimensionDefinitions.hpp"

// Ingoing Kerr-Schild, Cartesian, spin along z. Adapted from
// GRTLCollaboration/GRDzhadzha Source/Background/KerrSchild.hpp; the ADM
// (gamma_ij, K_ij, alpha, beta^i) are then converted to BSSN exactly as in
// KerrBH.impl.hpp (compute_determinant -> chi -> conformal h, trace-free A).
template <class data_t>
void KerrSchild::compute(Cell<data_t> current_cell) const
{
    using namespace TensorAlgebra;

    Vars<data_t> vars;
    VarsTools::assign(vars, 0.); // zero everything (Theta, Gamma, B, ...)

    Coordinates<data_t> coords(current_cell, m_dx, m_params.center);

    const double M = m_params.mass;
    const double a = m_params.spin;
    const double a2 = a * a;

    const data_t x = coords.x;
    const data_t y = coords.y;
    const data_t z = coords.z;

    // 3D coordinate radius, floored away from the ring singularity
    data_t rho2 = x * x + y * y + z * z;
    rho2 = simd_max(rho2, static_cast<data_t>(1e-12));

    // Kerr-Schild spheroidal radius r: r^4 - (rho2 - a2) r^2 - a2 z^2 = 0
    data_t r2 = 0.5 * (rho2 - a2) +
                sqrt(0.25 * (rho2 - a2) * (rho2 - a2) + a2 * z * z);
    r2 = simd_max(r2, static_cast<data_t>(1e-8));
    const data_t r = sqrt(r2);
    const data_t cos_theta = z / r;
    const data_t cos_theta2 = cos_theta * cos_theta;

    // H and the null vector l_i (spatial); l_t = 1
    const data_t H = M * r / (r2 + a2 * cos_theta2);
    const Tensor<1, data_t> el = {(r * x + a * y) / (r2 + a2),
                                  (r * y - a * x) / (r2 + a2), z / r};
    const data_t el_t = 1.0;

    // analytic gradients of H and l
    Tensor<1, data_t> dHdx;
    Tensor<1, data_t> dltdx;
    Tensor<2, data_t> dldx;
    get_KS_derivs(dHdx, dldx, dltdx, H, coords);

    // finite lapse (NOT the precollapsed sqrt(chi) of KerrBH)
    const data_t lapse = pow(1.0 + 2.0 * H * el_t * el_t, -0.5);

    // spatial metric gamma_ij -> vars.h (non-conformal for now)
    FOR(i, j) { vars.h[i][j] = delta(i, j) + 2.0 * H * el[i] * el[j]; }
    const auto gamma_UU = compute_inverse_sym(vars.h);

    // shift beta^i = gamma^{ij} 2 H l_j
    Tensor<1, data_t> shift;
    FOR(i)
    {
        shift[i] = 0.0;
        FOR(j) { shift[i] += gamma_UU[i][j] * 2.0 * H * el[j] * el_t; }
    }

    // d_k gamma_ij (last index = derivative). Use the GRChombo d1 type
    // Tensor<2, Tensor<1>> so compute_christoffel accepts it directly.
    Tensor<2, Tensor<1, data_t>> d1_gamma;
    FOR(i, j, k)
    {
        d1_gamma[i][j][k] = 2.0 * (el[i] * el[j] * dHdx[k] +
                                   H * el[i] * dldx[j][k] +
                                   H * el[j] * dldx[i][k]);
    }

    // d_i lapse
    Tensor<1, data_t> d1_lapse;
    FOR(i)
    {
        d1_lapse[i] = -pow(lapse, 3.0) * el_t *
                      (el_t * dHdx[i] + 2.0 * H * dltdx[i]);
    }

    // d_j shift^i, using shift^i = lapse^2 * (2 H l_i l_t)
    Tensor<2, data_t> d1_shift;
    FOR(i, j)
    {
        d1_shift[i][j] =
            2.0 * el_t * dHdx[j] * pow(lapse, 2.0) * el[i] +
            4.0 * el_t * H * lapse * d1_lapse[j] * el[i] +
            2.0 * el_t * H * pow(lapse, 2.0) * dldx[i][j] +
            2.0 * dltdx[j] * H * pow(lapse, 2.0) * el[i];
    }

    // extrinsic curvature: 2 alpha K_ij = D_i beta_j + D_j beta_i (stationary),
    // beta_j = gamma_jk beta^k. Store full K_ij in vars.A for now.
    const auto chris_phys = compute_christoffel(d1_gamma, gamma_UU);
    FOR(i, j)
    {
        vars.A[i][j] = 0.0;
        FOR(k)
        {
            vars.A[i][j] += vars.h[k][j] * d1_shift[k][i] +
                            vars.h[k][i] * d1_shift[k][j] +
                            (d1_gamma[k][i][j] + d1_gamma[k][j][i]) * shift[k];
            FOR(m)
            {
                vars.A[i][j] +=
                    -2.0 * chris_phys.ULL[k][i][j] * vars.h[k][m] * shift[m];
            }
        }
        vars.A[i][j] *= 0.5 / lapse;
    }

    // ---- ADM -> BSSN (as KerrBH.impl.hpp:68-93), but keep the FINITE lapse ----
    const data_t deth = compute_determinant(vars.h);
    const data_t chi = pow(deth, -1. / 3.);

    // vars.A currently holds the full K_ij; extract trace then make trace-free
    vars.K = compute_trace(vars.A, gamma_UU);
    make_trace_free(vars.A, vars.h, gamma_UU);

    FOR(i, j)
    {
        vars.h[i][j] *= chi;
        vars.A[i][j] *= chi;
    }
    vars.chi = chi;
    vars.lapse = lapse;
    FOR(i) { vars.shift[i] = shift[i]; }

    current_cell.store_vars(vars);
}

template <class data_t>
void KerrSchild::get_KS_derivs(Tensor<1, data_t> &dHdx,
                               Tensor<2, data_t> &dldx,
                               Tensor<1, data_t> &dltdx, const data_t &H,
                               const Coordinates<data_t> &coords) const
{
    using namespace TensorAlgebra;
    const double a = m_params.spin;
    const double a2 = a * a;

    Tensor<1, data_t> xx;
    xx[0] = coords.x;
    xx[1] = coords.y;
    xx[2] = coords.z;
    const data_t z = coords.z;

    data_t rho2 = xx[0] * xx[0] + xx[1] * xx[1] + xx[2] * xx[2];
    rho2 = simd_max(rho2, static_cast<data_t>(1e-12));
    const data_t rho = sqrt(rho2);

    data_t r2 = 0.5 * (rho2 - a2) +
                sqrt(0.25 * (rho2 - a2) * (rho2 - a2) + a2 * z * z);
    r2 = simd_max(r2, static_cast<data_t>(1e-8));
    const data_t r = sqrt(r2);
    const data_t cos_theta = z / r;
    const data_t cos_theta2 = cos_theta * cos_theta;

    // d rho / dx^i
    Tensor<1, data_t> drhodx;
    FOR(i) { drhodx[i] = xx[i] / rho; }

    // d r / dx^i
    const data_t disc = sqrt(0.25 * (rho2 - a2) * (rho2 - a2) + a2 * z * z);
    Tensor<1, data_t> drdx;
    FOR(i)
    {
        drdx[i] = 0.5 / r *
                  (rho * drhodx[i] +
                   0.5 / disc *
                       (drhodx[i] * rho * (rho2 - a2) +
                        delta(i, 2) * 2.0 * a2 * z));
    }

    // d cos_theta / dx^i
    Tensor<1, data_t> dcosthetadx;
    FOR(i) { dcosthetadx[i] = -z / r2 * drdx[i] + delta(i, 2) / r; }

    // d H / dx^i
    FOR(i)
    {
        dHdx[i] = H * (drdx[i] / r -
                       2.0 / (r2 + a2 * cos_theta2) *
                           (r * drdx[i] + a2 * cos_theta * dcosthetadx[i]));
    }

    // d_i l_j (last index is the derivative index)
    FOR(i)
    {
        dldx[0][i] = (xx[0] * drdx[i] + r * delta(i, 0) + a * delta(i, 1) -
                      2.0 * r * drdx[i] * (r * xx[0] + a * xx[1]) / (r2 + a2)) /
                     (r2 + a2);
        dldx[1][i] = (xx[1] * drdx[i] + r * delta(i, 1) - a * delta(i, 0) -
                      2.0 * r * drdx[i] * (r * xx[1] - a * xx[0]) / (r2 + a2)) /
                     (r2 + a2);
        dldx[2][i] = -xx[2] * drdx[i] / r2 + delta(i, 2) / r;
    }

    FOR(i) { dltdx[i] = 0.0; }
}

#endif /* KERRSCHILD_IMPL_HPP_ */
