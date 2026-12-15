#include "mantle-convection/fn/ConvectionSpeciesInventory.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>

namespace derivean::simulation::mantleConvection {

ConvectionSpeciesInventory unpackConvectionSpeciesInventory(const world::MaterialFields& fields,
                                                            std::size_t totalCells) {
    ConvectionSpeciesInventory inventory{};
    for (const auto& componentMass : fields.components) {
        if (std::ranges::find(inventory.componentKeys, componentMass.component) == inventory.componentKeys.end()) {
            inventory.componentKeys.push_back(componentMass.component);
        }
    }
    std::ranges::sort(inventory.componentKeys);
    const std::size_t speciesCount = inventory.componentKeys.size();
    inventory.cellSpeciesMassesKilograms.assign(totalCells * speciesCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        for (const auto& entry : world::componentsAt(fields, cellIndex)) {
            const auto found = std::ranges::lower_bound(inventory.componentKeys, entry.component);
            const std::size_t speciesIndex = static_cast<std::size_t>(found - inventory.componentKeys.begin());
            inventory.cellSpeciesMassesKilograms[cellIndex * speciesCount + speciesIndex] = entry.kilograms;
        }
    }
    return inventory;
}

std::expected<void, std::string> repackConvectionSpeciesInventory(const ConvectionSpeciesInventory& inventory,
                                                                  std::size_t totalCells,
                                                                  world::MaterialFields& fields) {
    const std::size_t speciesCount = inventory.componentKeys.size();
    fields.components.clear();
    fields.components.reserve(totalCells * speciesCount);
    fields.componentOffsets.resize(totalCells + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        fields.componentOffsets[cellIndex] = fields.components.size();
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            const double massKilograms = inventory.cellSpeciesMassesKilograms[cellIndex * speciesCount + speciesIndex];
            if (!std::isfinite(massKilograms) || massKilograms < 0.0) {
                return std::unexpected(
                    std::format("Mantle convection produced invalid species mass at cell {}", cellIndex));
            }
            if (massKilograms > 0.0) {
                fields.components.push_back({inventory.componentKeys[speciesIndex], massKilograms});
            }
        }
    }
    fields.componentOffsets[totalCells] = fields.components.size();
    return {};
}

std::expected<ConvectionBalanceAudit, std::string> verifyConvectionBalance(const world::MaterialFields& beforeFields,
                                                                           const world::MaterialFields& afterFields,
                                                                           double expectedEnergyInputJoules,
                                                                           double speciesRelativeTolerance,
                                                                           double energyRelativeTolerance) {
    std::map<std::uint32_t, world::CompensatedSum> beforeMasses;
    std::map<std::uint32_t, world::CompensatedSum> afterMasses;
    for (const auto& entry : beforeFields.components) {
        world::accumulate(beforeMasses[entry.component], entry.kilograms);
    }
    for (const auto& entry : afterFields.components) {
        world::accumulate(afterMasses[entry.component], entry.kilograms);
    }
    if (beforeMasses.size() != afterMasses.size()) {
        return std::unexpected("Mantle convection altered conserved species inventory");
    }
    double worstSpeciesError = 0.0;
    for (const auto& [componentKey, initialSum] : beforeMasses) {
        const auto match = afterMasses.find(componentKey);
        if (match == afterMasses.end()) {
            return std::unexpected(std::format("Mantle convection lost species {}", componentKey));
        }
        const double beforeMass = world::combined(initialSum);
        const double afterMass = world::combined(match->second);
        const double denominator = std::max({std::abs(beforeMass), std::abs(afterMass), 1.0});
        const double relativeError = std::abs(afterMass - beforeMass) / denominator;
        if (!std::isfinite(relativeError) || relativeError > speciesRelativeTolerance) {
            return std::unexpected(
                std::format("Mantle convection violated mass conservation for species {} (relativeError {:.3e})",
                            componentKey, relativeError));
        }
        worstSpeciesError = std::max(worstSpeciesError, relativeError);
    }

    world::CompensatedSum energyDeltaSum{};
    world::CompensatedSum energyNormSum{};
    const std::size_t cellCount = beforeFields.internalEnergyJoules.size();
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double initialEnergy = beforeFields.internalEnergyJoules[index];
        const double finalEnergy = afterFields.internalEnergyJoules[index];
        world::accumulate(energyDeltaSum, finalEnergy - initialEnergy);
        world::accumulate(energyNormSum, std::max(std::abs(initialEnergy), std::abs(finalEnergy)));
    }
    const double actualDelta = world::combined(energyDeltaSum);
    const double residual = actualDelta - expectedEnergyInputJoules;
    const double referenceScale = std::max({std::abs(actualDelta), std::abs(expectedEnergyInputJoules), 1.0});
    const double tolerance = energyRelativeTolerance * referenceScale +
                             64.0 * std::numeric_limits<double>::epsilon() * world::combined(energyNormSum);
    if (!std::isfinite(residual) || std::abs(residual) > tolerance) {
        return std::unexpected(
            std::format("Mantle convection failed energy balance check (residual {:.3e} J > tolerance {:.3e} J)",
                        residual, tolerance));
    }
    return ConvectionBalanceAudit{
        .maximumSpeciesMassRelativeError = worstSpeciesError,
        .netInternalEnergyChangeJoules = actualDelta,
        .energyBalanceResidualJoules = residual,
    };
}

} // namespace derivean::simulation::mantleConvection
