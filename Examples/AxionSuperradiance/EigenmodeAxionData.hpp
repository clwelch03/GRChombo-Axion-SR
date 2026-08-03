/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef EIGENMODEAXIONDATA_HPP_
#define EIGENMODEAXIONDATA_HPP_

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "MayDay.H"
#include "Potential.hpp"
#include "ScalarField.hpp"
#include "Tensor.hpp"
#include "UserVariables.hpp" //This files needs NUM_VARS - total no. components
#include "VarsTools.hpp"
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

//! Sets the initial axion cloud from the TRUE complex Leaver radial
//! eigenfunction R(r) of the |2,1,1> superradiant bound state, tabulated by
//! linear_rates/leaver_eigenfunction.py --dump-table.
//!
//! The hydrogenic seed (InitialAxionData) uses the approximate profile
//! r e^{-r/2a0}, which overlaps the true mode at only ~99% -> ~1% norm
//! contamination that (i) beats against the true tone and wrecks the E_nlm
//! measurement, (ii) is absorbed by the BH ~100x faster than the superradiant
//! trickle and wrecks Gamma_nlm. Seeding the true eigenfunction removes both.
//!
//! Field (real scalar, circular m=+1 state), with R evaluated at the
//! Boyer-Lindquist radius r_BL and the 1/r geometric factor at the code
//! (semi-isotropic) radius r_code:
//!     phi = (A/r_code) [ Re R(r_BL) x - Im R(r_BL) y ]
//!     Pi  = (omega + beta^phi)/lapse * S,
//!         S = (A/r_code) [ Im R(r_BL) x + Re R(r_BL) y ]  ( = d_t phi / omega )
//! The hydrogenic path is the special case R = A r e^{-r/2a0} (real, and with
//! r_BL identified with r_code, i.e. no BL map). Only phi, Pi are set here; the
//! metric is set separately by KerrBH.
//!
//! NB the lapse and shift in Pi are NOT optional. GRChombo evolves
//! d_t phi = lapse*Pi + beta^i d_i phi (ScalarField.impl.hpp), so
//! Pi = (d_t phi - beta^i d_i phi)/lapse, and KerrBH lays down a PRECOLLAPSED
//! lapse (sqrt(chi), not 1) and the analytic Kerr shift (not 0). Seeding
//! Pi = d_t phi -- as this class and InitialAxionData both used to -- is wrong
//! by (omega - m*w_drag)/(lapse*omega) ~ 1.26 at r_code = 2 and ~1.2 over the
//! whole cloud, i.e. Pi ~20-26% too small. That injects ~10% amplitude (~1%
//! energy) of counter-rotating component, which the hole absorbs ~100x faster
//! than the superradiant trickle -- the same contamination this class was built
//! to remove, which is why swapping hydrogenic -> eigenmode never fixed Gamma.
//!
//! Table lookup needs per-cell integer indexing, so (like TwoPunctures) this
//! MUST be looped with disable_simd(): compute takes Cell<double>.
class EigenmodeAxionData
{
  public:
    //! Input params for the eigenmode cloud
    struct params_t
    {
        double amplitude;   //!< overall amplitude A (= scalar_amplitude, |211>)
        double bh_mass;     //!< Kerr BH mass M (sets r_plus for the BL map)
        double kerr_spin;   //!< Kerr spin a (sets r_plus for the BL map)
        std::array<double, CH_SPACEDIM> center; //!< cloud / BH centre
        std::string table_file; //!< path to leaver_eigenfunction.py table
        //! true -> the table is the ingoing Kerr-Schild R_in(r) and the metric
        //! is KerrSchild, so map Cartesian -> KS spheroidal radius r (not the
        //! semi-isotropic BL map) and divide Pi by the finite KS lapse.
        bool kerr_schild = false;
    };

    //! Constructor: read + validate the tabulated eigenfunction once per level
    EigenmodeAxionData(const params_t a_params, const double a_dx)
        : m_dx(a_dx), m_params(a_params)
    {
        const double M = a_params.bh_mass;
        const double a = a_params.kerr_spin;
        m_r_plus = M + std::sqrt(M * M - a * a);

        read_table(a_params.table_file);
    }

    //! Compute the initial scalar vars on the grid (scalar cells only)
    void compute(Cell<double> current_cell) const
    {
        Coordinates<double> coords(current_cell, m_dx, m_params.center);
        const double x = coords.x;
        const double y = coords.y;
        const double z = coords.z;
        double r_code = coords.get_radius(); // full 3D (code) radius

        // Radius at which to look up the tabulated R. On the semi-isotropic BL
        // slice (KerrBH) that is the Boyer-Lindquist radius; on the ingoing
        // Kerr-Schild slice (KerrSchild) the table is R_in(r) and the KS
        // spheroidal radius r solves r^4 - (rho^2 - a^2) r^2 - a^2 z^2 = 0
        // (and equals the BL radius, since KS and BL share r).
        double r_table;
        if (m_params.kerr_schild)
        {
            const double a2 = m_params.kerr_spin * m_params.kerr_spin;
            const double rho2 = r_code * r_code;
            double r2 = 0.5 * (rho2 - a2) +
                        std::sqrt(0.25 * (rho2 - a2) * (rho2 - a2) + a2 * z * z);
            r2 = std::max(r2, 1e-8);
            r_table = std::sqrt(r2);
        }
        else
        {
            r_table =
                r_code * std::pow(1.0 + 0.25 * m_r_plus / r_code, 2.0);
        }

        // interpolate the complex eigenfunction at r_table
        double ReR, ImR;
        interp_R(r_table, ReR, ImR);

        const double A = m_params.amplitude;
        const double inv_r = 1.0 / r_code; // geometric 1/r for the Y_11 factor

        const double phi = A * inv_r * (ReR * x - ImR * y);

        // Pi = (d_t phi - beta^i d_i phi)/lapse. KerrBH has already run over
        // this same data (see AxionSuperradianceLevel::initialData), so read the
        // metric back rather than duplicating the Kerr formulae -- that also
        // picks up the theta dependence of the frame dragging for free.
        const double lapse = current_cell.load_vars(c_lapse);
        const double shift_x = current_cell.load_vars(c_shift1);
        const double shift_y = current_cell.load_vars(c_shift2);

        // The Kerr shift is purely azimuthal (KerrBH.impl.hpp sets only the phi
        // component), so beta^x = -beta^phi y, beta^y = +beta^phi x and hence
        // beta^phi = (x beta^y - y beta^x)/rho^2. The numerator vanishes with
        // rho on the z axis, so the epsilon gives beta_phi -> 0 there (and S
        // below vanishes there too, so Pi = 0 either way).
        const double rho2 = x * x + y * y;
        const double beta_phi = (x * shift_y - y * shift_x) / (rho2 + 1e-30);

        // With phi = Re[psi], psi = (A/r) R(r_BL) (x + i y):
        //   d_t phi   = +omega * S      and     d_phi phi = -S
        // so d_t phi - beta^phi d_phi phi = (omega + beta^phi) * S. Since
        // beta^phi = -2 M a r_BL / AA -> -Omega_H at the horizon, that bracket
        // IS the superradiance factor (omega - m Omega) for this m = 1 state.
        const double S = A * inv_r * (ImR * x + ReR * y);
        const double Pi = (m_omega + beta_phi) * S / lapse;

        ScalarField<Potential>::Vars<double> scalar_vars;
        scalar_vars.phi = phi;
        scalar_vars.Pi = Pi;

        // store only the scalar field vars; the metric is set by KerrBH
        current_cell.store_vars(scalar_vars);
    }

    //! Eigenfrequency E_nlm read from the table (used for the Pi seed)
    double omega() const { return m_omega; }
    //! (alpha, a) the table was generated for, for consistency checks
    double table_alpha() const { return m_table_alpha; }
    double table_spin() const { return m_table_a; }

  protected:
    //! Linear interpolation of R on the uniform r_BL grid, clamped to the ends
    void interp_R(double r_BL, double &ReR, double &ImR) const
    {
        double s = (r_BL - m_r0) / m_dr; // fractional grid index
        if (s <= 0.0)
        {
            ReR = m_ReR.front();
            ImR = m_ImR.front();
            return;
        }
        const int nlast = static_cast<int>(m_ReR.size()) - 1;
        if (s >= static_cast<double>(nlast))
        {
            ReR = m_ReR.back();
            ImR = m_ImR.back();
            return;
        }
        const int i = static_cast<int>(s);
        const double f = s - static_cast<double>(i);
        ReR = (1.0 - f) * m_ReR[i] + f * m_ReR[i + 1];
        ImR = (1.0 - f) * m_ImR[i] + f * m_ImR[i + 1];
    }

    //! Read the leaver_eigenfunction.py table: skip '#' comments, then a header
    //! line "N r0 dr E_nlm Gamma_nlm alpha a", then N rows "Re_R Im_R".
    void read_table(const std::string &path)
    {
        std::ifstream in(path);
        if (!in.good())
            MayDay::Error(("EigenmodeAxionData: cannot open eigenmode table '" +
                           path + "'")
                              .c_str());

        std::string line;
        // first non-comment, non-blank line is the numeric header
        int N = 0;
        double omega_I = 0.0;
        bool have_header = false;
        while (std::getline(in, line))
        {
            const size_t first = line.find_first_not_of(" \t\r\n");
            if (first == std::string::npos || line[first] == '#')
                continue;
            std::istringstream iss(line);
            iss >> N >> m_r0 >> m_dr >> m_omega >> omega_I >> m_table_alpha >>
                m_table_a;
            if (iss.fail() || N <= 1)
                MayDay::Error(("EigenmodeAxionData: malformed header in '" +
                               path + "'")
                                  .c_str());
            have_header = true;
            break;
        }
        if (!have_header)
            MayDay::Error(("EigenmodeAxionData: no header found in '" + path +
                           "'")
                              .c_str());

        m_ReR.reserve(N);
        m_ImR.reserve(N);
        double re, im;
        while (std::getline(in, line))
        {
            const size_t first = line.find_first_not_of(" \t\r\n");
            if (first == std::string::npos || line[first] == '#')
                continue;
            std::istringstream iss(line);
            if (!(iss >> re >> im))
                MayDay::Error(("EigenmodeAxionData: malformed data row in '" +
                               path + "'")
                                  .c_str());
            m_ReR.push_back(re);
            m_ImR.push_back(im);
        }
        if (static_cast<int>(m_ReR.size()) != N)
            MayDay::Error(
                ("EigenmodeAxionData: row count != N in '" + path + "'")
                    .c_str());
    }

    const double m_dx;
    const params_t m_params;
    double m_r_plus;      //!< outer horizon radius (BL) for the coordinate map
    double m_r0, m_dr;    //!< uniform r_BL grid: r_BL[i] = m_r0 + i*m_dr
    double m_omega;       //!< eigenfrequency E_nlm from the table
    double m_table_alpha; //!< alpha the table was generated for
    double m_table_a;     //!< spin a the table was generated for
    std::vector<double> m_ReR, m_ImR; //!< tabulated Re R, Im R
};

#endif /* EIGENMODEAXIONDATA_HPP_ */
