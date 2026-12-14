#pragma once
#include "initial-mixing-exchange/fn/Exchange.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "initial-mixing-regions/fn/Propose.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <format>

namespace derivean::engine::seededPlanet {
[[nodiscard]] inline std::expected<void, std::string> redistribute(
    std::span<world::MaterialPointInput> points, const world::MaterialFields& source,
    std::span<const simulation::thermodynamics::ThermodynamicState> material,
    simulation::initialMixing::Settings settings) {
    namespace mixing = simulation::initialMixing;
    const auto inventory = mixing::inventories(source, material);
    if (!inventory) {
        return std::unexpected(inventory.error());
    }
    const auto requests = mixing::propose(source, *inventory, settings);
    if (!requests) {
        return std::unexpected(requests.error());
    }
    const auto allocations = mixing::exchange(*inventory, *requests);
    if (!allocations) {
        return std::unexpected(allocations.error());
    }
    if (allocations->size() != points.size() || inventory->size() != points.size()) {
        return std::unexpected("Incomplete initial exchange for S01 points");
    }

    bool changed = false;
    for (std::size_t point = 0; point < points.size(); ++point) {
        const auto& before = (*inventory)[point];
        const auto& after = (*allocations)[point];
        if (before.ironKilograms == after.ironKilograms && before.silicateKilograms == after.silicateKilograms &&
            before.internalEnergyJoules == after.internalEnergyJoules) {
            continue;
        }
        if (settings.amplitude == 0) {
            return std::unexpected(std::format("Zero amplitude changed component kg or internal J at point {}", point));
        }
        changed |= before.ironKilograms != after.ironKilograms;
        auto& destination = points[point];
        destination.components.clear();
        if (after.ironKilograms != 0) {
            destination.components.push_back({simulation::thermodynamics::ironComponent, after.ironKilograms});
        }
        if (after.silicateKilograms != 0) {
            destination.components.push_back(
                {simulation::thermodynamics::forsteriteComponent, after.silicateKilograms});
        }
        destination.internalEnergyJoules = after.internalEnergyJoules;
    }
    if (settings.amplitude != 0 && !changed) {
        return std::unexpected(std::format("Seed {} amplitude {} produced no resolved Fe exchange across {} points",
                                           settings.seed, settings.amplitude, points.size()));
    }
    return {};
}
} // namespace derivean::engine::seededPlanet
