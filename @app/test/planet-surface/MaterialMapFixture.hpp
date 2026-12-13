#pragma once

#include "world-balance/fn/Quantities.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <stdexcept>

namespace derivean::application::test {

// The test supplies different stocks than the scenario. Leave only the last exterior cell unassigned.
inline auto materialMapFixture(const std::shared_ptr<const world::WorldGrid>& grid,
                               double rockEnergyJoulesPerKilogram = 3'980'000.) {
    const world::MaterialIdentity metal{"metal", 1}, rock{"silicate", 1};
    auto stock =
        world::makeInventory(grid, {{rock, "solid"}, {metal, "solid"}}, {{{{"sample", 1.}}}}, {"origin"}).value();
    const auto fill = [&](world::VolumeAddress address, const world::MaterialIdentity& identity, double density,
                          double energy) {
        const double mass = density * world::volumeCubicMeters(*grid, address);
        const world::MaterialPortion portion{.balance = world::makeBalance(mass, mass * energy).value(),
                                             .origin = address};
        if (!world::assignMaterial(stock, address, std::array{world::MaterialContribution{identity, portion}})) {
            throw std::runtime_error("Could not fill material map fixture");
        }
    };
    const auto& radii = grid->sphericalRadiiMeters;
    const auto surface = grid->transitionIntervals +
                         static_cast<std::uint32_t>(std::ranges::find(radii, grid->planetRadiusMeters) - radii.begin());
    for (std::uint32_t cell = 0; cell < grid->totalCellCount; ++cell) {
        fill(world::columnAddress(*grid, surface - 1, cell), rock, 3210., rockEnergyJoulesPerKilogram);
        if (cell + 1 < grid->totalCellCount &&
            !world::assignMaterial(stock, world::columnAddress(*grid, surface, cell), {})) {
            throw std::runtime_error("Could not assign exterior map volume");
        }
    }
    const auto middle = grid->panelWidth / 2;
    // A voxel around the origin of an even grid intersects eight different owners.
    const auto first = (grid->panelWidth - 1) / 2;
    for (auto column = first; column <= middle; ++column) {
        for (auto row = first; row <= middle; ++row) {
            for (auto plane = first; plane <= middle; ++plane) {
                fill({world::centerBlock, {column, row, plane}}, metal, 9520., 4'520'000.);
            }
        }
    }
    return std::make_shared<const world::MaterialInventory>(std::move(stock));
}

} // namespace derivean::application::test
