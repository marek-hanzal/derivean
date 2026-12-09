#include "crack-neighbor-opening/fn/EvaluatePrestressedCrackNeighborOpening.hpp"

#include "crack-neighbor-opening/fn/AssessCrackNeighborOpening.hpp"

#include <cmath>

namespace derivean::simulation::crackNeighborOpening {

std::optional<PrestressedCrackNeighborOpening> evaluatePrestressedCrackNeighborOpening(
    const crackBridgeRupture::CrackBridgeRuptureEvent& rupture, double driverStiffnessNewtonsPerMeter,
    double bridgeStiffnessNewtonsPerMeter, const CrackNeighborPreload& preload) noexcept {
    const double driverWithBridge = driverStiffnessNewtonsPerMeter + bridgeStiffnessNewtonsPerMeter;
    const double forceBefore = preload.placementForceNewtons + rupture.intactForceBeforeNewtons;
    const double forceAfter = forceBefore + rupture.intactForceIncreaseNewtons;
    if (!std::isfinite(driverWithBridge) || driverStiffnessNewtonsPerMeter <= 0.0 || bridgeStiffnessNewtonsPerMeter <= 0.0 ||
        !std::isfinite(preload.stiffnessNewtonsPerMeter) || preload.stiffnessNewtonsPerMeter <= 0.0 ||
        !std::isfinite(preload.placementForceNewtons) || preload.placementForceNewtons < 0.0 ||
        !std::isfinite(preload.freePeakTensionPascals) || !std::isfinite(preload.tensileLimitPascals) ||
        preload.tensileLimitPascals <= 0.0 || !std::isfinite(preload.cutAreaSquareMeters) || preload.cutAreaSquareMeters <= 0.0 ||
        !std::isfinite(rupture.intactForceBeforeNewtons) || rupture.intactForceBeforeNewtons <= 0.0 ||
        !std::isfinite(rupture.intactForceIncreaseNewtons) || rupture.intactForceIncreaseNewtons < 0.0 ||
        !std::isfinite(forceAfter)) return std::nullopt;

    const double tensionBefore = preload.freePeakTensionPascals + forceBefore / preload.cutAreaSquareMeters;
    const double tensionIncrease = rupture.intactForceIncreaseNewtons / preload.cutAreaSquareMeters;
    const double tensionAfter = tensionBefore + tensionIncrease;
    if (!std::isfinite(tensionBefore) || !std::isfinite(tensionAfter)) return std::nullopt;

    // Removal releases the neighbor's own stored energy and unloads the remaining parallel stiffness.
    const double stripCompliance = 1.0 / preload.stiffnessNewtonsPerMeter;
    const double beforeCompliance = stripCompliance + 1.0 / driverWithBridge;
    const double afterCompliance = stripCompliance + 1.0 / driverStiffnessNewtonsPerMeter;
    const auto releaseForCut = [](double neighborForceNewtons, double frameCompliance) {
        return (0.5 * (neighborForceNewtons * frameCompliance)) * neighborForceNewtons;
    };
    const auto opening = assessCrackNeighborOpening(releaseForCut(forceBefore, beforeCompliance),
        releaseForCut(forceAfter, afterCompliance), preload.cutAreaSquareMeters,
        preload.singleFaceEnergyJoulesPerSquareMeter, tensionBefore >= preload.tensileLimitPascals,
        tensionAfter >= preload.tensileLimitPascals);
    if (!opening) return std::nullopt;
    return PrestressedCrackNeighborOpening{*opening, preload.placementForceNewtons, forceBefore, forceAfter,
        beforeCompliance, afterCompliance, tensionBefore, tensionIncrease, preload.tensileLimitPascals};
}

} // namespace derivean::simulation::crackNeighborOpening
