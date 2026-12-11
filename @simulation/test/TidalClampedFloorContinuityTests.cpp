#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::test {

int runTidalClampedFloorContinuityTests() {
    int failureCount = 0;

    // Issue #139 v3: Clamped-start (u_unclamped < 1e-12) phase continuity across x = 0.5, u = 1e-12, and all unclamped
    // regimes.
    const astronomy::PlanetaryOrbitConfiguration baseConfiguration{};
    astronomy::PlanetaryOrbitConfiguration clampedReviewConfiguration = baseConfiguration;
    clampedReviewConfiguration.initialEarthMoonDistanceMeters = 14.0e6;
    clampedReviewConfiguration.presentEarthMoonDistanceMeters = 1.2e9;

    const double totalMass = baseConfiguration.earthMassKilograms + baseConfiguration.moonMassKilograms;
    const double reducedMass = (baseConfiguration.earthMassKilograms * baseConfiguration.moonMassKilograms) / totalMass;
    constexpr double clampedFloorNormalizedDistancePower = 1.0e-12;
    const double clampedNormalizedInitialDistance = clampedReviewConfiguration.initialEarthMoonDistanceMeters /
                                                    clampedReviewConfiguration.presentEarthMoonDistanceMeters;
    const double clampedNormalizedDistancePowerZero = std::pow(clampedNormalizedInitialDistance, 6.5);
    const double clampedNormalizedDistancePowerRatePerSecond =
        (1.0 - clampedNormalizedDistancePowerZero) / clampedReviewConfiguration.tidalCalibrationHorizonSeconds;
    const double clampedOrbitalAngularMomentumScale =
        (reducedMass *
         std::sqrt(testGravitationalConstant * totalMass * clampedReviewConfiguration.presentEarthMoonDistanceMeters)) /
        clampedReviewConfiguration.earthMomentOfInertiaKilogramMetersSquared;
    const double unclampTransitionSeconds =
        clampedReviewConfiguration.tidalCalibrationHorizonSeconds *
        ((clampedFloorNormalizedDistancePower - clampedNormalizedDistancePowerZero) /
         (1.0 - clampedNormalizedDistancePowerZero));

    constexpr double beforeHalfProgressSeconds = 71005.835674;
    constexpr double afterHalfProgressSeconds = 71005.837094;
    constexpr double halfProgressDeltaSeconds = afterHalfProgressSeconds - beforeHalfProgressSeconds;
    const auto beforeHalfProgressState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, beforeHalfProgressSeconds);
    const auto afterHalfProgressState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, afterHalfProgressSeconds);
    const double expectedClampedSpinRateRadiansPerSecond = beforeHalfProgressState.spinAngularVelocityRadiansPerSecond;
    const double expectedHalfProgressIncrementRadians =
        expectedClampedSpinRateRadiansPerSecond * halfProgressDeltaSeconds;
    const double halfProgressIncrementRelativeError = std::abs((afterHalfProgressState.integratedSpinAngleRadians -
                                                                beforeHalfProgressState.integratedSpinAngleRadians) -
                                                               expectedHalfProgressIncrementRadians) /
                                                      expectedHalfProgressIncrementRadians;
    const double beforeHalfProgressAbsoluteRelativeError =
        std::abs(beforeHalfProgressState.integratedSpinAngleRadians -
                 expectedClampedSpinRateRadiansPerSecond * beforeHalfProgressSeconds) /
        (expectedClampedSpinRateRadiansPerSecond * beforeHalfProgressSeconds);
    const double afterHalfProgressAbsoluteRelativeError =
        std::abs(afterHalfProgressState.integratedSpinAngleRadians -
                 expectedClampedSpinRateRadiansPerSecond * afterHalfProgressSeconds) /
        (expectedClampedSpinRateRadiansPerSecond * afterHalfProgressSeconds);

    astronomy::PlanetaryOrbitConfiguration shiftedBeforeHalfConfiguration = clampedReviewConfiguration;
    shiftedBeforeHalfConfiguration.initialEpochAgeSeconds = beforeHalfProgressSeconds;
    const auto shiftedHalfProgressState =
        astronomy::evaluatePlanetaryAstronomy(shiftedBeforeHalfConfiguration, halfProgressDeltaSeconds);
    const double shiftedHalfProgressRelativeError =
        std::abs(shiftedHalfProgressState.integratedSpinAngleRadians - expectedHalfProgressIncrementRadians) /
        expectedHalfProgressIncrementRadians;
    const double halfProgressSunDirectionDeltaRadians = std::acos(std::clamp(
        math::computeDotProduct(beforeHalfProgressState.sunDirectionUnit, afterHalfProgressState.sunDirectionUnit),
        -1.0, 1.0));

    const auto evaluateSplitQuadratureSpinPhaseRadians =
        [&](const astronomy::PlanetaryOrbitConfiguration& epochConfiguration, double startEpochAgeSeconds,
            double durationSeconds, int unclampedPanelCount) {
            const double remainingClampedSeconds =
                std::clamp(unclampTransitionSeconds - startEpochAgeSeconds, 0.0, durationSeconds);
            const double remainingUnclampedSeconds = durationSeconds - remainingClampedSeconds;
            double totalPhaseRadians = 0.0;
            if (remainingClampedSeconds > 0.0) {
                totalPhaseRadians +=
                    evaluateFourPointQuadratureSpinPhaseRadians(epochConfiguration, remainingClampedSeconds, 1);
            }
            if (remainingUnclampedSeconds > 0.0) {
                astronomy::PlanetaryOrbitConfiguration unclampedSegmentConfiguration = epochConfiguration;
                unclampedSegmentConfiguration.initialEpochAgeSeconds = startEpochAgeSeconds + remainingClampedSeconds;
                totalPhaseRadians += evaluateFourPointQuadratureSpinPhaseRadians(
                    unclampedSegmentConfiguration, remainingUnclampedSeconds, unclampedPanelCount);
            }
            return totalPhaseRadians;
        };

    constexpr double unclampCrossingHalfWidthSeconds = 1.0e-3;
    const double belowUnclampSeconds = unclampTransitionSeconds - unclampCrossingHalfWidthSeconds;
    const double aboveUnclampSeconds = unclampTransitionSeconds + unclampCrossingHalfWidthSeconds;
    const auto belowUnclampState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, belowUnclampSeconds);
    const auto aboveUnclampState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, aboveUnclampSeconds);
    astronomy::PlanetaryOrbitConfiguration shiftedBelowUnclampConfiguration = clampedReviewConfiguration;
    shiftedBelowUnclampConfiguration.initialEpochAgeSeconds = belowUnclampSeconds;
    const auto shiftedAcrossUnclampState =
        astronomy::evaluatePlanetaryAstronomy(shiftedBelowUnclampConfiguration, 2.0 * unclampCrossingHalfWidthSeconds);
    const double expectedAcrossUnclampQuadratureRadians = evaluateSplitQuadratureSpinPhaseRadians(
        shiftedBelowUnclampConfiguration, belowUnclampSeconds, 2.0 * unclampCrossingHalfWidthSeconds, 1);
    const double directAcrossUnclampRelativeError =
        std::abs((aboveUnclampState.integratedSpinAngleRadians - belowUnclampState.integratedSpinAngleRadians) -
                 expectedAcrossUnclampQuadratureRadians) /
        expectedAcrossUnclampQuadratureRadians;
    const double shiftedAcrossUnclampRelativeError =
        std::abs(shiftedAcrossUnclampState.integratedSpinAngleRadians - expectedAcrossUnclampQuadratureRadians) /
        expectedAcrossUnclampQuadratureRadians;

    const std::array<double, 9> probeRelativeProgressValues{
        1.0e-8, 1.0e-6, 0.999e-5, 1.001e-5, 1.0e-4, 1.0e-2, 0.499, 0.501, 1.0,
    };
    double maximumClampedStartQuadratureRelativeError = 0.0;
    for (const double targetUnclampedRelativeProgress : probeRelativeProgressValues) {
        const double totalDurationSeconds =
            unclampTransitionSeconds + (targetUnclampedRelativeProgress * clampedFloorNormalizedDistancePower) /
                                           clampedNormalizedDistancePowerRatePerSecond;
        const auto evaluatedClampedStartState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, totalDurationSeconds);
        const int suffixPanelCount = (targetUnclampedRelativeProgress > 0.05) ? 16 : 1;
        const double referenceSplitPhaseRadians = evaluateSplitQuadratureSpinPhaseRadians(
            clampedReviewConfiguration, 0.0, totalDurationSeconds, suffixPanelCount);
        const double splitRelativeError =
            std::abs(evaluatedClampedStartState.integratedSpinAngleRadians - referenceSplitPhaseRadians) /
            referenceSplitPhaseRadians;
        maximumClampedStartQuadratureRelativeError =
            std::max(maximumClampedStartQuadratureRelativeError, splitRelativeError);
    }

    const double belowUnclampedHalfSeconds =
        unclampTransitionSeconds +
        (0.5 * (1.0 - 1.0e-9) * clampedFloorNormalizedDistancePower) / clampedNormalizedDistancePowerRatePerSecond;
    const double aboveUnclampedHalfSeconds =
        unclampTransitionSeconds +
        (0.5 * (1.0 + 1.0e-9) * clampedFloorNormalizedDistancePower) / clampedNormalizedDistancePowerRatePerSecond;
    const auto belowUnclampedHalfState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, belowUnclampedHalfSeconds);
    const auto aboveUnclampedHalfState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, aboveUnclampedHalfSeconds);
    const double expectedBelowUnclampedHalfRadians =
        evaluateSplitQuadratureSpinPhaseRadians(clampedReviewConfiguration, 0.0, belowUnclampedHalfSeconds, 16);
    const double expectedAboveUnclampedHalfRadians =
        evaluateSplitQuadratureSpinPhaseRadians(clampedReviewConfiguration, 0.0, aboveUnclampedHalfSeconds, 16);
    const double unclampedHalfBoundaryContinuityError =
        std::abs(((aboveUnclampedHalfState.integratedSpinAngleRadians / aboveUnclampedHalfSeconds) -
                  (belowUnclampedHalfState.integratedSpinAngleRadians / belowUnclampedHalfSeconds)) -
                 ((expectedAboveUnclampedHalfRadians / aboveUnclampedHalfSeconds) -
                  (expectedBelowUnclampedHalfRadians / belowUnclampedHalfSeconds))) /
        (expectedBelowUnclampedHalfRadians / belowUnclampedHalfSeconds);

    const double clampedSplitFirstDurationSeconds = 0.5 * unclampTransitionSeconds;
    const double clampedSplitTotalDurationSeconds = unclampTransitionSeconds + 1.0e5;
    astronomy::PlanetaryOrbitConfiguration clampedSplitMidpointConfiguration = clampedReviewConfiguration;
    clampedSplitMidpointConfiguration.initialEpochAgeSeconds = clampedSplitFirstDurationSeconds;
    const auto clampedSplitFirstState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, clampedSplitFirstDurationSeconds);
    const auto clampedSplitSecondState = astronomy::evaluatePlanetaryAstronomy(
        clampedSplitMidpointConfiguration, clampedSplitTotalDurationSeconds - clampedSplitFirstDurationSeconds);
    const auto clampedSplitFullState =
        astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, clampedSplitTotalDurationSeconds);
    const double clampedCrossingSemigroupError = std::abs((clampedSplitFirstState.integratedSpinAngleRadians +
                                                           clampedSplitSecondState.integratedSpinAngleRadians) -
                                                          clampedSplitFullState.integratedSpinAngleRadians) /
                                                 clampedSplitFullState.integratedSpinAngleRadians;

    double maximumClampedLargeSpanRelativeError = 0.0;
    for (const double largeSpanDurationSeconds :
         std::array{100.0e6 * testSecondsPerSiderealYear, baseConfiguration.tidalCalibrationHorizonSeconds}) {
        const auto evaluatedLargeClampedState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, largeSpanDurationSeconds);
        const double unclampedSpanSeconds = largeSpanDurationSeconds - unclampTransitionSeconds;
        const double normalizedDistancePowerEnd =
            clampedNormalizedDistancePowerZero + clampedNormalizedDistancePowerRatePerSecond * largeSpanDurationSeconds;
        const double analyticUnclampedIntegral = (13.0 / (14.0 * clampedNormalizedDistancePowerRatePerSecond)) *
                                                 (std::pow(normalizedDistancePowerEnd, 14.0 / 13.0) -
                                                  std::pow(clampedFloorNormalizedDistancePower, 14.0 / 13.0));
        const double analyticClampedPhaseRadians =
            unclampTransitionSeconds * expectedClampedSpinRateRadiansPerSecond +
            (clampedReviewConfiguration.presentSiderealAngularVelocityRadiansPerSecond +
             clampedOrbitalAngularMomentumScale) *
                unclampedSpanSeconds -
            clampedOrbitalAngularMomentumScale * analyticUnclampedIntegral;
        maximumClampedLargeSpanRelativeError =
            std::max(maximumClampedLargeSpanRelativeError,
                     std::abs(evaluatedLargeClampedState.integratedSpinAngleRadians - analyticClampedPhaseRadians) /
                         analyticClampedPhaseRadians);
    }

    requireSimulationCondition(
        failureCount,
        clampedNormalizedDistancePowerZero < clampedFloorNormalizedDistancePower &&
            beforeHalfProgressState.spinAngularVelocityRadiansPerSecond ==
                afterHalfProgressState.spinAngularVelocityRadiansPerSecond &&
            halfProgressIncrementRelativeError < 1.0e-7 && beforeHalfProgressAbsoluteRelativeError < 1.0e-14 &&
            afterHalfProgressAbsoluteRelativeError < 1.0e-14 && shiftedHalfProgressRelativeError < 1.0e-14 &&
            halfProgressSunDirectionDeltaRadians < 1.0e-5 && directAcrossUnclampRelativeError < 1.0e-7 &&
            shiftedAcrossUnclampRelativeError < 1.0e-14 && maximumClampedStartQuadratureRelativeError < 1.0e-14 &&
            unclampedHalfBoundaryContinuityError < 1.0e-14 && clampedCrossingSemigroupError < 1.0e-14 &&
            maximumClampedLargeSpanRelativeError < 1.0e-13,
        "#139 v3: Clamped-start (u < 1e-12) phase integrates constant floor smoothly across x = 0.5, u = 1e-12 "
        "transition, and all unclamped regimes");

    return failureCount;
}

} // namespace derivean::simulation::test
