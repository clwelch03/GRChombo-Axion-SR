/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BINARYBHSCALARTAGGINGCRITERION_HPP_
#define BINARYBHSCALARTAGGINGCRITERION_HPP_

#include "Cell.hpp"
#include "Coordinates.hpp"
#include "DimensionDefinitions.hpp"
#include "FourthOrderDerivatives.hpp"
#include "SphericalExtraction.hpp"
#include "Tensor.hpp"

//! Tagging for a BBH inspiral inside a scalar cloud. Extends the standard
//! ChiPunctureExtractionTaggingCriterion (chi second-derivatives + Weyl4
//! extraction spheres + puncture-horizon coverage) with a deterministic
//! "cloud zone": cells within m_cloud_radius of the grid centre are refined to
//! at least m_cloud_level. This guarantees the scalar cloud (scale r_phi =
//! M/alpha^2, centred on the binary COM) stays resolved regardless of how dilute
//! it is -- a value/gradient threshold would miss a low-amplitude cloud. Set
//! cloud_tagging_level = 0 to disable (recovers the pure BBH criterion).
class BinaryBHScalarTaggingCriterion
{
  protected:
    const double m_dx;
    const int m_level;
    const int m_max_level;
    const bool m_track_punctures;
    const bool m_activate_extraction;
    const FourthOrderDerivatives m_deriv;
    const spherical_extraction_params_t m_params;
    const std::vector<double> m_puncture_masses;
    const std::vector<std::array<double, CH_SPACEDIM>> &m_puncture_coords;
    const double m_cloud_radius;
    const int m_cloud_level;
    const std::array<double, CH_SPACEDIM> m_center;

  public:
    template <class data_t> struct Vars
    {
        data_t chi; //!< Conformal factor

        template <typename mapping_function_t>
        void enum_mapping(mapping_function_t mapping_function)
        {
            using namespace VarsTools;
            define_enum_mapping(mapping_function, c_chi, chi);
        }
    };

    BinaryBHScalarTaggingCriterion(
        const double dx, const int a_level, const int a_max_level,
        const spherical_extraction_params_t a_params,
        const std::vector<std::array<double, CH_SPACEDIM>> &a_puncture_coords,
        const double a_cloud_radius, const int a_cloud_level,
        const std::array<double, CH_SPACEDIM> a_center,
        const bool activate_extraction = false,
        const bool track_punctures = false,
        const std::vector<double> a_puncture_masses = {1.0, 1.0})
        : m_dx(dx), m_level(a_level), m_max_level(a_max_level),
          m_track_punctures(track_punctures),
          m_activate_extraction(activate_extraction), m_deriv(dx),
          m_params(a_params), m_puncture_masses(a_puncture_masses),
          m_puncture_coords(a_puncture_coords), m_cloud_radius(a_cloud_radius),
          m_cloud_level(a_cloud_level), m_center(a_center)
    {
        CH_assert(m_puncture_masses.size() == m_puncture_coords.size());
    };

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        // metric curvature: second derivatives of chi
        const auto d2 = m_deriv.template diff2<Vars>(current_cell);
        data_t mod_d2_chi = 0;
        FOR(idir, jdir) { mod_d2_chi += d2.chi[idir][jdir] * d2.chi[idir][jdir]; }
        data_t criterion = m_dx * sqrt(mod_d2_chi);

        // enforce resolution at the Weyl4 extraction spheres. Refine only a
        // SHELL around each extraction radius (thick enough to cover the
        // interpolation/derivative stencil), NOT the solid interior ball: a
        // ball of radius 1.2*R_extr was refining the whole r<84 M interior to
        // the extraction level (~700 level-2 boxes). The interior is already
        // refined by chi-curvature / puncture coverage where it matters.
        if (m_activate_extraction)
        {
            for (int iradius = 0; iradius < m_params.num_extraction_radii;
                 ++iradius)
            {
                if (m_level < m_params.extraction_levels[iradius])
                {
                    const Coordinates<data_t> coords(current_cell, m_dx,
                                                     m_params.center);
                    const data_t r = coords.get_radius();
                    const double R = m_params.extraction_radii[iradius];
                    const double shell = 0.1 * R; // half-width, scales with R
                    // tag where (R - shell) < r < (R + shell)
                    data_t inner =
                        simd_conditional(simd_compare_lt(R - shell, r), 100.0,
                                         criterion);
                    criterion = simd_conditional(
                        simd_compare_lt(r, R + shell), inner, criterion);
                }
            }
        }

        // cloud zone: keep the scalar overdensity around the COM resolved to at
        // least m_cloud_level out to m_cloud_radius
        if (m_cloud_level > 0 && m_level < m_cloud_level)
        {
            const Coordinates<data_t> coords(current_cell, m_dx, m_center);
            const data_t r = coords.get_radius();
            auto regrid = simd_compare_lt(r, m_cloud_radius);
            criterion = simd_conditional(regrid, 100.0, criterion);
        }

        // ensure the puncture horizons are covered by the top levels
        if ((m_level > (m_max_level - 3)) && (m_track_punctures == 1))
        {
            const double factor = pow(2.0, m_max_level - m_level - 1);
            for (int ipuncture = 0; ipuncture < m_puncture_masses.size();
                 ++ipuncture)
            {
                const Coordinates<data_t> coords(current_cell, m_dx,
                                                 m_puncture_coords[ipuncture]);
                const data_t r = coords.get_radius();
                auto regrid = simd_compare_lt(
                    r, 1.5 * factor * m_puncture_masses[ipuncture]);
                criterion = simd_conditional(regrid, 100.0, criterion);
            }
        }

        current_cell.store_vars(criterion, 0);
    }
};

#endif /* BINARYBHSCALARTAGGINGCRITERION_HPP_ */
