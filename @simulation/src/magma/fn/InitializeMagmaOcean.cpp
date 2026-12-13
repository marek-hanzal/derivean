#include "magma/fn/InitializeMagmaOcean.hpp"

#include "magma/fn/ConservesMantleInventory.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::magma {
std::optional<MagmaOcean> initializeMagmaOcean(world::MaterialInventory& inventory,
                                               const chemistry::ElementMasses& elements,
                                               const SettledSilicates& settled, const impact::ImpactBudget& budget) {
    const auto& grid = *inventory.grid;
    const auto& profile = settled.profile;
    const auto count = grid.totalCellCount;
    if (!count || grid.panelWidth != settled.panelWidth || profile.shells.empty() ||
        profile.shells.size() >= grid.sphericalRadiiMeters.size() ||
        settled.deposits.size() != profile.shells.size() * count) {
        return {};
    }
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
        for (std::uint32_t index = 0; index < count; ++index) {
            const auto address = world::columnAddress(grid, layer.radialIndex, index);
            const auto& deposit = settled.deposits[depth * count + index];
            const auto balance = world::makeBalance(deposit.massKilograms, deposit.enthalpyJoules);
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
