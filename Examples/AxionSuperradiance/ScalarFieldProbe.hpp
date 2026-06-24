/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SCALARFIELDPROBE_HPP_
#define SCALARFIELDPROBE_HPP_

#include "InterpolationQuery.hpp"
#include "SmallDataIO.hpp"
#include "UserVariables.hpp"
#include <array>
#include <string>
#include <vector>

//! Records phi and Pi at a single fixed point each call, appending a
//! [time, phi, Pi] line to a text file. Used to extract the cloud's
//! oscillation frequency omega_R by fitting / FFT of phi(t).
class ScalarFieldProbe
{
  private:
    const std::array<double, CH_SPACEDIM> m_point; //!< probe location
    const double m_dt;
    const double m_time;
    const double m_restart_time;

  public:
    ScalarFieldProbe(const std::array<double, CH_SPACEDIM> &a_point,
                     double a_dt, double a_time, double a_restart_time)
        : m_point(a_point), m_dt(a_dt), m_time(a_time),
          m_restart_time(a_restart_time)
    {
    }

    //! Templated on the interpolator type so it works with any Lagrange order.
    //! The interpolator should already have been refreshed by the caller.
    template <typename interpolator_t>
    void execute_query(interpolator_t *a_interpolator,
                       const std::string &a_filename) const
    {
        CH_assert(a_interpolator != nullptr);

        std::vector<double> ix(1, m_point[0]), iy(1, m_point[1]),
            iz(1, m_point[2]);
        std::vector<double> interp_phi(1), interp_Pi(1);

        InterpolationQuery query(1);
        query.setCoords(0, ix.data())
            .setCoords(1, iy.data())
            .setCoords(2, iz.data())
            .addComp(c_phi, interp_phi.data(), Derivative::LOCAL,
                     VariableType::evolution)
            .addComp(c_Pi, interp_Pi.data(), Derivative::LOCAL,
                     VariableType::evolution);
        a_interpolator->interp(query);

        // write the header only on the first step after start / restart
        bool first_step = (m_time < m_restart_time + 1.5 * m_dt);
        SmallDataIO file(a_filename, m_dt, m_time, m_restart_time,
                         SmallDataIO::APPEND, first_step);
        if (first_step)
            file.write_header_line({"phi", "Pi"}, "time");
        file.write_time_data_line({interp_phi[0], interp_Pi[0]});
    }
};

#endif /* SCALARFIELDPROBE_HPP_ */
