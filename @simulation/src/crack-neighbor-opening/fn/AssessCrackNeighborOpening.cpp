#include "crack-neighbor-opening/fn/AssessCrackNeighborOpening.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crackNeighborOpening {

std::optional<CrackNeighborOpening> assessCrackNeighborOpening(double availableBeforeJoules,
    double availableAfterJoules, double ligamentAreaSquareMeters, double singleFaceEnergyJoulesPerSquareMeter,
    bool canInitiateBefore, bool canInitiateAfter) noexcept {
    const double surfaceEnergy = 2.0 * singleFaceEnergyJoulesPerSquareMeter;
    const double separationCost = surfaceEnergy * ligamentAreaSquareMeters;
    if (!std::isfinite(separationCost) || separationCost <= 0.0 || ligamentAreaSquareMeters <= 0.0 ||
        singleFaceEnergyJoulesPerSquareMeter <= 0.0 || !std::isfinite(availableBeforeJoules) ||
        availableBeforeJoules < 0.0 || !std::isfinite(availableAfterJoules) || availableAfterJoules < availableBeforeJoules)
        return std::nullopt;

    const double maximumArea = availableAfterJoules / surfaceEnergy;
    if (!std::isfinite(maximumArea)) return std::nullopt;

    // Classify in area coordinates so a query at the reported limit uses the same boundary.
    const bool alreadyCritical = canInitiateBefore && ligamentAreaSquareMeters <= availableBeforeJoules / surfaceEnergy;
    const bool opensAtRupture = !alreadyCritical && canInitiateAfter && ligamentAreaSquareMeters <= maximumArea;
    const double separationWork = opensAtRupture ? std::min(separationCost, availableAfterJoules) : 0.0;
    const auto outcome = alreadyCritical ? CrackNeighborOutcome::AlreadyCritical :
        (opensAtRupture ? CrackNeighborOutcome::OpenedAtBridgeRupture : CrackNeighborOutcome::Held);
    return CrackNeighborOpening{
        .outcome = outcome,
        .availableBeforeJoules = availableBeforeJoules,
        .availableAfterJoules = availableAfterJoules,
        .separationCostJoules = separationCost,
        .maximumLigamentAreaSquareMeters = maximumArea,
        .separationWorkJoules = separationWork,
        .excessReleaseJoules = opensAtRupture ? availableAfterJoules - separationWork : 0.0,
    };
}

} // namespace derivean::simulation::crackNeighborOpening
