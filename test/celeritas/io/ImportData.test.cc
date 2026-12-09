//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/io/ImportData.test.cc
//---------------------------------------------------------------------------//
#include "celeritas/io/ImportData.hh"

#include <cmath>

#include "celeritas/UnitTypes.hh"
#include "celeritas/io/ImportUnits.hh"
#include "celeritas/phys/PDGNumber.hh"

#include "celeritas_test.hh"

namespace celeritas
{
namespace test
{
//---------------------------------------------------------------------------//

TEST(ImportDataTest, convert_to_native)
{
    // Pick a unit system with different time and length units from native one
    UnitSystem const usys = UnitSystem::native == UnitSystem::clhep
                                ? UnitSystem::si
                                : UnitSystem::clhep;

    ImportData data;
    data.units = to_cstring(usys);

    inp::Particle par;
    par.decay_constant = 1;
    data.particles.push_back(par);

    ImportProcess proc;
    proc.lambda.x_units = ImportUnits::mev;
    proc.lambda.y_units = ImportUnits::len_inv;
    inp::UniformGrid grid;
    grid.x = {std::log(1e-3), std::log(1e2)};
    grid.y = {1, 2};
    proc.lambda.grids.push_back(grid);
    data.processes.push_back(proc);

    data.em_options.eloss.light.min_range = 1;
    data.em_options.eloss.heavy.min_range = 2;
    data.em_options.msc.lambda_limit = 3;

    data.msc_physics.urban.xs[pdg::electron()] = {grid};
    data.msc_physics.wentzel_vi.xs[pdg::positron()] = {grid};

    convert_to_native(&data);
    EXPECT_EQ(units::NativeTraits::label(), data.units);

    // Decay constant has units of inverse time
    ASSERT_EQ(1, data.particles.size());
    EXPECT_SOFT_EQ(1 / native_value_from(usys, ImportUnits::time),
                   data.particles[0].decay_constant);

    // Table x values are log(E/MeV) and are unchanged; y values are scaled
    ASSERT_EQ(1, data.processes.size());
    auto const& result = data.processes[0].lambda.grids.at(0);
    EXPECT_EQ(grid.x[Bound::lo], result.x[Bound::lo]);
    EXPECT_EQ(grid.x[Bound::hi], result.x[Bound::hi]);
    double const len_inv = native_value_from(usys, ImportUnits::len_inv);
    EXPECT_SOFT_EQ(1 * len_inv, result.y[0]);
    EXPECT_SOFT_EQ(2 * len_inv, result.y[1]);

    // EM option lengths are scaled
    double const len = native_value_from(usys, ImportUnits::len);
    auto const& em = data.em_options;
    EXPECT_SOFT_EQ(1 * len, em.eloss.light.min_range);
    EXPECT_SOFT_EQ(2 * len, em.eloss.heavy.min_range);
    EXPECT_SOFT_EQ(3 * len, em.msc.lambda_limit);

    // MSC cross sections are MeV^2 / len
    double const mev_sq_per_len
        = native_value_from(usys, ImportUnits::mev_sq_per_len);
    for (auto const* model :
         {&data.msc_physics.urban, &data.msc_physics.wentzel_vi})
    {
        ASSERT_EQ(1, model->xs.size());
        auto const& msc_grids = model->xs.begin()->second;
        ASSERT_EQ(1, msc_grids.size());
        EXPECT_EQ(grid.x[Bound::lo], msc_grids[0].x[Bound::lo]);
        EXPECT_SOFT_EQ(1 * mev_sq_per_len, msc_grids[0].y[0]);
        EXPECT_SOFT_EQ(2 * mev_sq_per_len, msc_grids[0].y[1]);
    }
}

//---------------------------------------------------------------------------//
}  // namespace test
}  // namespace celeritas
