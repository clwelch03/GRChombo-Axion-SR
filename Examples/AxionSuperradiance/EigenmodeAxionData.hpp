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
//! contamination that (i) beats against the true tone and wrecks the omega_R
//! measurement, (ii) is absorbed by the BH ~100x faster than the superradiant
//! trickle and wrecks omega_I. Seeding the true eigenfunction removes both.
//!
//! Field (real scalar, circular m=+1 state), with R evaluated at the
//! Boyer-Lindquist radius r_BL and the 1/r geometric factor at the code
//! (semi-isotropic) radius r_code:
//!     phi = (A/r_code) [ Re R(r_BL) x - Im R(r_BL) y ]
//!     Pi  = (A omega/r_code) [ Im R(r_BL) x + Re R(r_BL) y ]
//! The hydrogenic path is the special case R = A r e^{-r/2a0} (real, and with
//! r_BL identified with r_code, i.e. no BL map). Only phi, Pi are set here; the
//! metric is set separately by KerrBH.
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
        double r_code = coords.get_radius(); // semi-isotropic (code) radius

        // Boyer-Lindquist radius (KerrBH.impl.hpp): the metric is in
        // semi-isotropic coords, but the Leaver R(r) lives in BL radius.
        const double r_BL = r_code * std::pow(1.0 + 0.25 * m_r_plus / r_code, 2.0);

        // interpolate the complex eigenfunction at r_BL
        double ReR, ImR;
        interp_R(r_BL, ReR, ImR);

        const double A = m_params.amplitude;
        const double inv_r = 1.0 / r_code; // geometric 1/r for the Y_11 factor

        const double phi = A * inv_r * (ReR * x - ImR * y);
        const double Pi = A * m_omega * inv_r * (ImR * x + ReR * y);

        ScalarField<Potential>::Vars<double> scalar_vars;
        scalar_vars.phi = phi;
        scalar_vars.Pi = Pi;

        // store only the scalar field vars; the metric is set by KerrBH
        current_cell.store_vars(scalar_vars);
    }

    //! Eigenfrequency omega_R read from the table (used for the Pi seed)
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
    //! line "N r0 dr omega_R omega_I alpha a", then N rows "Re_R Im_R".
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
    double m_omega;       //!< eigenfrequency omega_R from the table
    double m_table_alpha; //!< alpha the table was generated for
    double m_table_a;     //!< spin a the table was generated for
    std::vector<double> m_ReR, m_ImR; //!< tabulated Re R, Im R
};

#endif /* EIGENMODEAXIONDATA_HPP_ */
