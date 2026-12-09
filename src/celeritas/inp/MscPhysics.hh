//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/inp/MscPhysics.hh
//---------------------------------------------------------------------------//
#pragma once

#include <map>
#include <vector>

#include "corecel/inp/Grid.hh"
#include "celeritas/phys/PDGNumber.hh"

namespace celeritas
{
namespace inp
{
//---------------------------------------------------------------------------//
/*!
 * Tabulated cross sections for a multiple scattering model.
 *
 * Each particle the model applies to has one macroscopic transport cross
 * section grid per material, indexed by physics material. The grid's x values
 * are \f$ \log(E / \mathrm{MeV}) \f$ and its y values are the cross section
 * scaled by \f$ E^2 \f$, in \f$ \mathrm{MeV}^2 / \mathrm{len} \f$. The grid
 * bounds give the model's energy limits for the particle, so they must be the
 * same for all materials.
 */
struct MscModel
{
    //! Scaled cross sections [log MeV -> MeV^2 / len] per particle, material
    std::map<PDGNumber, std::vector<UniformGrid>> xs;

    //! Whether the model has data and is to be used
    explicit operator bool() const { return !xs.empty(); }
};

//---------------------------------------------------------------------------//
/*!
 * Multiple scattering models.
 *
 * Each model applies to the particles in its cross section tables, within the
 * energy range of their grids.
 */
struct MscPhysics
{
    //! Urban multiple scattering
    MscModel urban;
    //! Wentzel VI multiple scattering
    MscModel wentzel_vi;
};

//---------------------------------------------------------------------------//
}  // namespace inp
}  // namespace celeritas
