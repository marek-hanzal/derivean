#include "crack-neighbor-opening/fn/EvaluateCrackNeighborOpening.hpp"

#include "crack-neighbor-opening/fn/AssessCrackNeighborOpening.hpp"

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
    if (!std::isfinite(displacement) || displacement <= 0.0 || !std::isfinite(forceBefore) || forceBefore <= 0.0 ||
        !std::isfinite(forceIncrease) || forceIncrease < 0.0 || driverStiffnessNewtonsPerMeter <= 0.0 ||
        bridgeStiffnessNewtonsPerMeter <= 0.0 || !std::isfinite(driverAndBridgeStiffness)) return std::nullopt;

    // If the bridge stays intact, some energy remains stored in the bridge and driver after removing the neighbor.
    const double availableBefore = (0.5 * forceBefore * (driverStiffnessNewtonsPerMeter / driverAndBridgeStiffness)) * displacement;
    // Once the bridge has broken, the neighbor and driver hold all the elastic energy of the remaining frame.
    const double availableAfter = (0.5 * forceBefore + 0.5 * forceIncrease) * displacement;
    return assessCrackNeighborOpening(availableBefore, availableAfter,
        ligamentAreaSquareMeters, singleFaceEnergyJoulesPerSquareMeter, true, true);
}

} // namespace derivean::simulation::crackNeighborOpening
