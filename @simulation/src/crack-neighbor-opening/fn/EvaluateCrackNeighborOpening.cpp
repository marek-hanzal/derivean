#include "crack-neighbor-opening/fn/EvaluateCrackNeighborOpening.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crackNeighborOpening {

std::optional<CrackNeighborOpening> evaluateCrackNeighborOpening(
    const crackBridgeRupture::CrackBridgeRuptureEvent& bridgeRupture, double driverStiffnessNewtonsPerMeter,
    double bridgeStiffnessNewtonsPerMeter, double ligamentAreaSquareMeters,
    double singleFaceEnergyJoulesPerSquareMeter) noexcept {
    const double displacement = bridgeRupture.endDisplacementMeters;
    const double forceBefore = bridgeRupture.intactForceBeforeNewtons;
    const double forceIncrease = bridgeRupture.intactForceIncreaseNewtons;
    const double driverAndBridgeStiffness = driverStiffnessNewtonsPerMeter + bridgeStiffnessNewtonsPerMeter;
    const double surfaceEnergy = 2.0 * singleFaceEnergyJoulesPerSquareMeter;
    const double separationCost = surfaceEnergy * ligamentAreaSquareMeters;
    if (!std::isfinite(displacement) || displacement <= 0.0 || !std::isfinite(forceBefore) || forceBefore <= 0.0 ||
        !std::isfinite(forceIncrease) || forceIncrease < 0.0 || driverStiffnessNewtonsPerMeter <= 0.0 ||
        bridgeStiffnessNewtonsPerMeter <= 0.0 || !std::isfinite(driverAndBridgeStiffness) ||
        !std::isfinite(separationCost) || separationCost <= 0.0 || ligamentAreaSquareMeters <= 0.0 ||
        singleFaceEnergyJoulesPerSquareMeter <= 0.0) return std::nullopt;

    // If the bridge stays intact, some energy remains stored in the bridge and driver after removing the neighbor.
    const double availableBefore = (0.5 * forceBefore * (driverStiffnessNewtonsPerMeter / driverAndBridgeStiffness)) * displacement;
    // Once the bridge has broken, the neighbor and driver hold all the elastic energy of the remaining frame.
    const double availableAfter = (0.5 * forceBefore + 0.5 * forceIncrease) * displacement;
    const double maximumArea = availableAfter / surfaceEnergy;
    if (!std::isfinite(availableAfter) || !std::isfinite(maximumArea)) return std::nullopt;

    // Classify in area coordinates so a query at the displayed limit uses the same boundary.
    const bool alreadyCritical = ligamentAreaSquareMeters <= availableBefore / surfaceEnergy;
    const bool opensAtRupture = !alreadyCritical && ligamentAreaSquareMeters <= maximumArea;
    const double separationWork = opensAtRupture ? std::min(separationCost, availableAfter) : 0.0;
    const auto outcome = alreadyCritical ? CrackNeighborOutcome::AlreadyCritical :
        (opensAtRupture ? CrackNeighborOutcome::OpenedAtBridgeRupture : CrackNeighborOutcome::Held);
    return CrackNeighborOpening{
        .outcome = outcome,
        .availableBeforeJoules = availableBefore,
        .availableAfterJoules = availableAfter,
        .separationCostJoules = separationCost,
        .maximumLigamentAreaSquareMeters = maximumArea,
        .separationWorkJoules = separationWork,
        .excessReleaseJoules = opensAtRupture ? availableAfter - separationWork : 0.0,
    };
}

} // namespace derivean::simulation::crackNeighborOpening
