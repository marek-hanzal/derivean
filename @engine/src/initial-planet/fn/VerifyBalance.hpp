#pragma once
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-planet/schema/Balance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <cmath>
#include <expected>
#include <format>
#include <string>

namespace derivean::engine::initialPlanet {
// Check the private totals after verifying each occupied volume, its rest momentum and S04 recovery.
// Sum the actual S01 columns once, irrespective of how much vacuum the spatial index covers.
[[nodiscard]] inline std::expected<Balance, std::string> verifyBalance(const world::MaterialFields& fields,
                                                                       std::span<const world::ComponentMass> inventory,
                                                                       const auto& occupied,
                                                                       double gravitationalEnergyJoules) {
    using simulation::thermodynamics::forsteriteComponent;
    using simulation::thermodynamics::ironComponent;
    world::CompensatedSum iron;
    world::CompensatedSum silicate;
    world::CompensatedSum energy;
    for (const auto& [component, kilograms] : fields.components) {
        if (component == ironComponent) {
            world::accumulate(iron, kilograms);
        } else if (component == forsteriteComponent) {
            world::accumulate(silicate, kilograms);
        } else {
            return std::unexpected(
                std::format("Unexpected dry planet component {} at {:.17g} kg", component, kilograms));
        }
    }
    for (const auto joules : fields.internalEnergyJoules) {
        world::accumulate(energy, joules);
    }

    // Use the S06 projection budget for each extensive sum. Scale signed energies before cancellation.
    constexpr double tolerance = simulation::hydrostatic::relativeLayerVolumeTolerance;
    const auto prescribed = [&](std::uint32_t key) {
        const auto found = std::ranges::find(inventory, key, &world::ComponentMass::component);
        return found == inventory.end() ? 0. : found->kilograms;
    };
    const Balance result{world::combined(iron), world::combined(silicate), world::combined(energy),
                         gravitationalEnergyJoules};
    const double ironKilograms = prescribed(ironComponent);
    const double silicateKilograms = prescribed(forsteriteComponent);
    if (!(std::abs(result.ironMassKilograms - ironKilograms) <= tolerance * ironKilograms &&
          std::abs(result.silicateMassKilograms - silicateKilograms) <= tolerance * silicateKilograms)) {
        return std::unexpected(std::format("Initial Fe {:.17g} kg, Mg2SiO4 {:.17g} kg, expected {:.17g} kg and "
                                           "{:.17g} kg within {:.17g} relative",
                                           result.ironMassKilograms, result.silicateMassKilograms, ironKilograms,
                                           silicateKilograms, tolerance));
    }
    world::CompensatedSum expectedEnergy, absoluteEnergy;
    for (const auto& shell : occupied) {
        world::accumulate(expectedEnergy, shell.internalEnergyJoules);
        world::accumulate(absoluteEnergy, std::abs(shell.internalEnergyJoules));
    }
    const double scale = world::combined(absoluteEnergy);
    if (occupied.empty() || !std::isfinite(scale) ||
        !(std::abs(result.internalEnergyJoules - world::combined(expectedEnergy)) <= tolerance * scale)) {
        return std::unexpected(std::format("Initial internal energy {:.17g} J, expected {:.17g} J within {:.17g} J",
                                           result.internalEnergyJoules, world::combined(expectedEnergy),
                                           tolerance * scale));
    }
    return result;
}
} // namespace derivean::engine::initialPlanet
