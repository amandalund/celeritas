//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/em/xs/WentzelMacroXsCalculator.hh
//---------------------------------------------------------------------------//
#pragma once

#include "corecel/Assert.hh"
#include "corecel/Macros.hh"
#include "corecel/Types.hh"
#include "celeritas/em/data/WentzelOKVIData.hh"
#include "celeritas/em/data/WentzelVIMscData.hh"
#include "celeritas/mat/MaterialView.hh"
#include "celeritas/phys/ParticleTrackView.hh"

#include "WentzelHelper.hh"
#include "WentzelTransportXsCalculator.hh"

namespace celeritas
{
//---------------------------------------------------------------------------//
/*!
 * Calculate macroscopic cross sections for the Wentzel VI MSC model.
 *
 * Wentzel VI splits elastic scattering at an angle \f$ \theta_\text{min} \f$:
 * smaller-angle ("soft") collisions are combined into multiple scattering, and
 * larger-angle ("hard") collisions are sampled individually as single
 * scattering. For a given \f$ \cos\theta_\text{min} \f$ this calculates, in
 * one loop over the elements of the material:
 * - the transport cross section below \f$ \theta_\text{min} \f$, whose
 *   inverse is the effective transport mean free path of the soft collisions;
 *   and
 * - the total cross section above \f$ \theta_\text{min} \f$ (up to the
 *   maximum nuclear scattering angle), which is the rate of hard collisions.
 *
 * Both are zero if \f$ \theta_\text{min} \f$ is not below the maximum
 * nuclear scattering angle.
 *
 * \note This performs the same calculation as the Geant4 method
 * G4WentzelVIModel::ComputeTransportXSectionPerVolume, which returns the
 * transport cross section and stores the total cross section in \c xtsec .
 */
class WentzelMacroXsCalculator
{
  public:
    //!@{
    //! \name Type aliases
    using Energy = units::MevEnergy;
    using XsUnits = units::Native;  // [1/len]
    //!@}

    //! Macroscopic cross sections [1/len]
    struct Result
    {
        real_type transport{0};  //!< Transport xs below the angle
        real_type total{0};  //!< Total xs above the angle
    };

  public:
    // Construct with particle, material, and precalculatad Wentzel data
    inline CELER_FUNCTION WentzelMacroXsCalculator(
        ParticleTrackView const& particle,
        MaterialView const& material,
        NativeCRef<WentzelVIMscData> const& data,
        NativeCRef<WentzelOKVIData> const& wentzel,
        Energy cutoff);

    // Compute the cross sections below and above the given angle
    inline CELER_FUNCTION Result operator()(real_type cos_thetamin) const;

  private:
    ParticleTrackView const& particle_;
    MaterialView const& material_;
    NativeCRef<WentzelOKVIData> const& wentzel_;
    CoulombIds const& ids_;
    Energy cutoff_;
};

//---------------------------------------------------------------------------//
// INLINE DEFINITIONS
//---------------------------------------------------------------------------//
/*!
 * Construct with shared model and material data.
 */
CELER_FUNCTION WentzelMacroXsCalculator::WentzelMacroXsCalculator(
    ParticleTrackView const& particle,
    MaterialView const& material,
    NativeCRef<WentzelVIMscData> const& data,
    NativeCRef<WentzelOKVIData> const& wentzel,
    Energy cutoff)
    : particle_(particle)
    , material_(material)
    , wentzel_(wentzel)
    , ids_(data.ids)
    , cutoff_(cutoff)
{
}

//---------------------------------------------------------------------------//
/*!
 * Compute the cross sections below and above the given angle.
 */
CELER_FUNCTION auto WentzelMacroXsCalculator::operator()(
    real_type cos_thetamin) const -> Result
{
    CELER_EXPECT(cos_thetamin <= 1);

    Result result;
    for (auto elcomp_id : range(ElementComponentId(material_.num_elements())))
    {
        AtomicNumber z = material_.element_record(elcomp_id).atomic_number();
        WentzelHelper helper(particle_, material_, z, wentzel_, ids_, cutoff_);

        real_type cos_thetamax = helper.cos_thetamax_nuclear();
        if (cos_thetamax < cos_thetamin)
        {
            real_type fraction = material_.elements()[elcomp_id.get()].fraction;
            result.transport += fraction
                                * WentzelTransportXsCalculator(
                                    particle_, helper)(cos_thetamin);
            result.total
                += fraction
                   * (helper.calc_xs_nuclear(cos_thetamin, cos_thetamax)
                      + helper.calc_xs_electron(cos_thetamin, cos_thetamax));
        }
    }
    result.transport *= material_.number_density();
    result.total *= material_.number_density();

    CELER_ENSURE(result.transport >= 0 && result.total >= 0);
    return result;
}

//---------------------------------------------------------------------------//
}  // namespace celeritas
