/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef DIAGNOSTICVARIABLES_HPP
#define DIAGNOSTICVARIABLES_HPP

// assign an enum to each variable
enum
{
    c_Ham,

    c_Mom,

    c_rhoE,  //!< conserved energy density (alpha rho - beta.S) sqrt(gamma),
             //!< zeroed outside the flux shell; volume sum = E_cloud
    c_fluxE, //!< radial conserved-energy flux density; sphere integral = F(r)

    NUM_DIAGNOSTIC_VARS
};

namespace DiagnosticVariables
{
static const std::array<std::string, NUM_DIAGNOSTIC_VARS> variable_names = {
    "Ham",

    "Mom",

    "rhoE",

    "fluxE"};
}

#endif /* DIAGNOSTICVARIABLES_HPP */
