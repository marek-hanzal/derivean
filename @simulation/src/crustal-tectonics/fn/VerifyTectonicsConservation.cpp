#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>

namespace derivean::simulation::crustalTectonics {

std::expected<TectonicsConservationAudit, std::string> verifyTectonicsConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    double expectedEnergyChangeJoules, double energyFluxScaleJoules, double speciesRelativeTolerance,
    double energyRelativeTolerance) {
    std::map<std::uint32_t, world::CompensatedSum> beforeSpecies;
    std::map<std::uint32_t, world::CompensatedSum> afterSpecies;
    for (const auto& entry : beforeFields.components) {
        world::accumulate(beforeSpecies[entry.component], entry.kilograms);
    }
    for (const auto& entry : afterFields.components) {
        world::accumulate(afterSpecies[entry.component], entry.kilograms);
    }
    if (beforeSpecies.size() != afterSpecies.size()) {
        return std::unexpected(std::format("{} altered conserved species inventory", stageName));
    }

    double maximumSpeciesError = 0.0;
    for (const auto& [componentKey, beforeSum] : beforeSpecies) {
        const auto match = afterSpecies.find(componentKey);
        if (match == afterSpecies.end()) {
            return std::unexpected(std::format("{} lost conserved species {}", stageName, componentKey));
        }
        const double beforeMass = world::combined(beforeSum);
        const double afterMass = world::combined(match->second);
        const double relativeError =
            std::abs(afterMass - beforeMass) / std::max({std::abs(beforeMass), std::abs(afterMass), 1.0});
        if (!std::isfinite(relativeError) || relativeError > speciesRelativeTolerance) {
            return std::unexpected(
                std::format("{} violated mass conservation for species {} (relativeError {:.3e} > {:.3e})", stageName,
                            componentKey, relativeError, speciesRelativeTolerance));
        }
        maximumSpeciesError = std::max(maximumSpeciesError, relativeError);
    }

    const std::size_t totalCells = world::cellCount(afterFields);
    world::CompensatedSum netEnergyChangeSum{};
    world::CompensatedSum energyMagnitudeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double beforeEnergy = beforeFields.internalEnergyJoules[cellIndex];
        const double afterEnergy = afterFields.internalEnergyJoules[cellIndex];
        world::accumulate(netEnergyChangeSum, afterEnergy - beforeEnergy);
        world::accumulate(energyMagnitudeSum, std::max(std::abs(beforeEnergy), std::abs(afterEnergy)));
    }
    const double netInternalEnergyChange = world::combined(netEnergyChangeSum);
    const double balanceResidual = netInternalEnergyChange - expectedEnergyChangeJoules;
    const double energyScale =
        std::max({std::abs(netInternalEnergyChange), std::abs(expectedEnergyChangeJoules), energyFluxScaleJoules, 1.0});
    const double roundingBound = 64.0 * std::numeric_limits<double>::epsilon() * world::combined(energyMagnitudeSum);
    const double energyTolerance = energyRelativeTolerance * energyScale + roundingBound;
    if (!std::isfinite(balanceResidual) || std::abs(balanceResidual) > energyTolerance) {
        return std::unexpected(std::format("{} failed energy balance check (residual {:.3e} J > tolerance {:.3e} J)",
                                           stageName, balanceResidual, energyTolerance));
    }

    return TectonicsConservationAudit{
        .maximumSpeciesMassRelativeError = maximumSpeciesError,
        .netInternalEnergyChangeJoules = netInternalEnergyChange,
        .energyBalanceResidualJoules = balanceResidual,
    };
}

} // namespace derivean::simulation::crustalTectonics
