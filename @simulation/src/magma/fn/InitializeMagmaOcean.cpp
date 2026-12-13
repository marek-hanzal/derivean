#include "magma/fn/InitializeMagmaOcean.hpp"

#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::magma {
std::optional<MagmaOcean> initializeMagmaOcean(world::MaterialInventory& inventory, const SettledSilicates& settled) {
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
        const auto interval = meltingInterval(shell.samplePressurePascals);
        if (!interval) {
            return {};
        }
        for (std::uint32_t index = 0; index < count; ++index) {
            const auto address = world::columnAddress(grid, layer.radialIndex, index);
            const auto& deposit = settled.deposits[depth * count + index];
            const auto recipe = depth == 0 ? index + 1 : 0;
            const auto fractions = silicateFractions(inventory.compositions.at(recipe));
            const auto reading = readSilicate(deposit.massKilograms, deposit.enthalpyJoules, shell,
                                              profile.referencePotentialTemperatureKelvin, *interval);
            if (!fractions || !reading) {
                return {};
            }
            const auto state = silicateAtPressure(shell.samplePressurePascals, reading->temperatureKelvin);
            if (!state) {
                return {};
            }
            const double energy =
                deposit.massKilograms * (state->internalEnergyJoulesPerKilogram + formationOffset(*fractions));
            ocean.assemblyReferenceChangeJoules += energy - deposit.enthalpyJoules;
            const auto balance = world::makeBalance(deposit.massKilograms, energy);
            if (!balance) {
                return {};
            }
            const world::MaterialContribution contribution{retainedSilicateIdentity(), {*balance, recipe, 0, address}};
            if (!world::assignMaterial(inventory, address, std::span(&contribution, 1))) {
                return {};
            }
        }
    }
    if (!refreshMagmaOcean(ocean, inventory)) {
        return {};
    }
    return ocean;
}

} // namespace derivean::simulation::magma
