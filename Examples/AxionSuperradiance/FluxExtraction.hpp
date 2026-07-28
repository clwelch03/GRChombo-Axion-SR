/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef FLUXEXTRACTION_HPP_
#define FLUXEXTRACTION_HPP_

#include "SphericalExtraction.hpp"

//! Integrates the conserved-energy flux density c_fluxE (filled by
//! CloudEnergyDiagnostics; it already carries all metric factors) over the
//! extraction spheres, giving the outward energy flux F(r) through each
//! radius. Appends one row [time, F(r_1), F(r_2), ...] per call.
//! Superradiance check: F(r_inner) > 0 (energy leaving the BH) while
//! F(r_outer) ~ 0 (bound mode), and Gamma_nlm = F(r_inner) / (2 E_cloud).
class FluxExtraction : public SphericalExtraction
{
  public:
    FluxExtraction(const spherical_extraction_params_t &a_params, double a_dt,
                   double a_time, bool a_first_step,
                   double a_restart_time = 0.0)
        : SphericalExtraction(a_params, a_dt, a_time, a_first_step,
                              a_restart_time)
    {
        add_var(c_fluxE, VariableType::diagnostic);
    }

    //! Extract, integrate over each sphere, write [time, F(r_i)...]
    void execute_query(AMRInterpolator<Lagrange<4>> *a_interpolator,
                       const std::string &a_filename)
    {
        extract(a_interpolator);

        // the var already contains alpha sqrt(gamma) (-T^i_t) shat_i; the
        // spherical geometry supplies the flat r^2 sin(theta) measure
        std::vector<double> flux_integrals;
        auto integrand = [](std::vector<double> &data, double, double, double)
        { return data[0]; };
        add_integrand(integrand, flux_integrals, IntegrationMethod::simpson,
                      IntegrationMethod::trapezium);
        integrate();

        // one label per integrand; write_integrals emits one column per
        // extraction radius (same layout as the Weyl4 mode files)
        std::vector<std::string> labels = {"F_E outward"};
        write_integrals(a_filename, {flux_integrals}, labels);
    }
};

#endif /* FLUXEXTRACTION_HPP_ */
