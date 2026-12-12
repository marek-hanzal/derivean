#include "magma/fn/InitializeMagmaOcean.hpp"

#include "magma/fn/ConservesMantleInventory.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::magma {
std::optional<MagmaOcean> initializeMagmaOcean(world::MaterialInventory& inventory,
                                               const chemistry::ElementMasses& elements,
                                               const SettledSilicates& settled, const impact::ImpactBudget& budget) {
    const auto& grid = *inventory.grid;
    const auto& profile = settled.profile;
    const auto width = settled.panelWidth;
    const auto count = world::surfaceCellCount(width);
    if (!grid.panelWidth || !width || width % grid.panelWidth || profile.shells.empty() ||
        profile.shells.size() >= grid.sphericalRadiiMeters.size() ||
        settled.deposits.size() != profile.shells.size() * count) {
        return {};
    }
    const auto stride = width / grid.panelWidth;
    MagmaOcean ocean;
    ocean.referencePotentialTemperatureKelvin = profile.referencePotentialTemperatureKelvin;
    ocean.layers.reserve(profile.shells.size());
    ocean.upperLayerDepthMeters = grid.planetRadiusMeters - profile.shells.front().sampleRadiusMeters;
    for (std::size_t depth = 0; depth < profile.shells.size(); ++depth) {
        auto& layer = ocean.layers.emplace_back();
        const auto& shell = profile.shells[depth];
        layer.shell = shell;
        layer.radialIndex = grid.transitionIntervals + static_cast<std::uint32_t>(profile.shells.size() - 1 - depth);
        if (grid.sphericalRadiiMeters[profile.shells.size() - depth] != shell.outerRadiusMeters ||
            grid.sphericalRadiiMeters[profile.shells.size() - depth - 1] != shell.innerRadiusMeters) {
            return {};
        }
        // Nonlinear equilibrium is evaluated before restriction. Only extensive quantities add.
        for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
            const auto address = world::columnAddress(grid, layer.radialIndex, index);
            const auto row = index / grid.panelWidth;
            const auto column = index % grid.panelWidth;
            SilicateDeposit total;
            for (std::uint32_t vertical = 0; vertical < stride; ++vertical) {
                const auto first = depth * count + (row * stride + vertical) * width + column * stride;
                for (std::uint32_t horizontal = 0; horizontal < stride; ++horizontal) {
                    const auto& portion = settled.deposits[first + horizontal];
                    total.massKilograms += portion.massKilograms;
                    total.enthalpyJoules += portion.enthalpyJoules;
                }
            }
            const auto balance = world::makeBalance(total.massKilograms, total.enthalpyJoules);
            if (!balance) {
                return {};
            }
            const world::MaterialContribution contribution{retainedSilicateIdentity(), {*balance, 0, 0, address}};
            if (!world::assignMaterial(inventory, address, std::span(&contribution, 1))) {
                return {};
            }
        }
    }
    if (!refreshMagmaOcean(ocean, inventory) || !conservesMantleInventory(ocean, elements, budget)) {
        return {};
    }
    return ocean;
}

} // namespace derivean::simulation::magma
