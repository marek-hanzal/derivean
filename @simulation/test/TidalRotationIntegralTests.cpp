#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::test {

int runTidalRotationIntegralTests() {
    int failureCount = 0;

    // Issue #139: Tidal rotation integral quadratic Taylor coefficient (-2/169), branch-boundary continuity, and
    // analytic agreement.
    const astronomy::PlanetaryOrbitConfiguration baseConfiguration{};
    const double normalizedInitialDistance =
        baseConfiguration.initialEarthMoonDistanceMeters / baseConfiguration.presentEarthMoonDistanceMeters;
    const double normalizedDistancePowerZero = std::pow(normalizedInitialDistance, 6.5);
    const double normalizedDistancePowerRatePerSecond =
        (1.0 - normalizedDistancePowerZero) / baseConfiguration.tidalCalibrationHorizonSeconds;
    const double totalMass = baseConfiguration.earthMassKilograms + baseConfiguration.moonMassKilograms;
    const double reducedMass = (baseConfiguration.earthMassKilograms * baseConfiguration.moonMassKilograms) / totalMass;
    const double orbitalAngularMomentumScale =
        (reducedMass *
         std::sqrt(testGravitationalConstant * totalMass * baseConfiguration.presentEarthMoonDistanceMeters)) /
        baseConfiguration.earthMomentOfInertiaKilogramMetersSquared;

    const std::array<double, 2> probeInitialAgesSeconds{0.0, baseConfiguration.tidalCalibrationHorizonSeconds};
    const std::array<double, 9> probeRelativeProgressValues{
        1.0e-8, 1.0e-6, 0.999e-5, 1.001e-5, 1.0e-4, 1.0e-2, 0.499, 0.501, 1.0,
    };
    const std::array<double, 2> branchBoundaries{1.0e-5, 0.5};

    double maximumQuadratureRelativeError = 0.0;
    double maximumBoundaryContinuityError = 0.0;
    double maximumBoundarySemigroupError = 0.0;
    double presentTaylorBoundaryAbsoluteJumpRadians = 0.0;

    for (const double initialAgeSeconds : probeInitialAgesSeconds) {
        astronomy::PlanetaryOrbitConfiguration epochConfiguration = baseConfiguration;
        epochConfiguration.initialEpochAgeSeconds = initialAgeSeconds;
        const double normalizedDistancePowerStart =
            normalizedDistancePowerZero + normalizedDistancePowerRatePerSecond * initialAgeSeconds;

        for (const double targetRelativeProgress : probeRelativeProgressValues) {
            const double stepDurationSeconds =
                (targetRelativeProgress * normalizedDistancePowerStart) / normalizedDistancePowerRatePerSecond;
            const auto evaluatedState = astronomy::evaluatePlanetaryAstronomy(epochConfiguration, stepDurationSeconds);
            const int panelCount = (targetRelativeProgress > 0.05) ? 16 : 1;
            const double referenceSpinPhaseRadians =
                evaluateFourPointQuadratureSpinPhaseRadians(epochConfiguration, stepDurationSeconds, panelCount);
            const double relativeSpinPhaseError =
                std::abs(evaluatedState.integratedSpinAngleRadians - referenceSpinPhaseRadians) /
                referenceSpinPhaseRadians;
            maximumQuadratureRelativeError = std::max(maximumQuadratureRelativeError, relativeSpinPhaseError);
        }

        for (const double boundaryRelativeProgress : branchBoundaries) {
            const int boundaryPanelCount = (boundaryRelativeProgress > 0.05) ? 16 : 1;
            const double belowBoundaryDurationSeconds =
                (boundaryRelativeProgress * (1.0 - 1.0e-9) * normalizedDistancePowerStart) /
                normalizedDistancePowerRatePerSecond;
            const double aboveBoundaryDurationSeconds =
                (boundaryRelativeProgress * (1.0 + 1.0e-9) * normalizedDistancePowerStart) /
                normalizedDistancePowerRatePerSecond;
            const auto belowBoundaryState =
                astronomy::evaluatePlanetaryAstronomy(epochConfiguration, belowBoundaryDurationSeconds);
            const auto aboveBoundaryState =
                astronomy::evaluatePlanetaryAstronomy(epochConfiguration, aboveBoundaryDurationSeconds);
            const double belowBoundaryMeanRate =
                belowBoundaryState.integratedSpinAngleRadians / belowBoundaryDurationSeconds;
            const double aboveBoundaryMeanRate =
                aboveBoundaryState.integratedSpinAngleRadians / aboveBoundaryDurationSeconds;
            const double expectedBelowPhaseRadians = evaluateFourPointQuadratureSpinPhaseRadians(
                epochConfiguration, belowBoundaryDurationSeconds, boundaryPanelCount);
            const double expectedAbovePhaseRadians = evaluateFourPointQuadratureSpinPhaseRadians(
                epochConfiguration, aboveBoundaryDurationSeconds, boundaryPanelCount);
            const double expectedBelowReferenceRate = expectedBelowPhaseRadians / belowBoundaryDurationSeconds;
            const double expectedAboveReferenceRate = expectedAbovePhaseRadians / aboveBoundaryDurationSeconds;
            const double boundaryContinuityError = std::abs((aboveBoundaryMeanRate - belowBoundaryMeanRate) -
                                                            (expectedAboveReferenceRate - expectedBelowReferenceRate)) /
                                                   expectedBelowReferenceRate;
            maximumBoundaryContinuityError = std::max(maximumBoundaryContinuityError, boundaryContinuityError);

            if (initialAgeSeconds == baseConfiguration.tidalCalibrationHorizonSeconds &&
                boundaryRelativeProgress == 1.0e-5) {
                presentTaylorBoundaryAbsoluteJumpRadians = std::abs(
                    (aboveBoundaryState.integratedSpinAngleRadians - belowBoundaryState.integratedSpinAngleRadians) -
                    (expectedAbovePhaseRadians - expectedBelowPhaseRadians));
            }

            const double spanningDurationSeconds =
                (1.2 * boundaryRelativeProgress * normalizedDistancePowerStart) / normalizedDistancePowerRatePerSecond;
            const double halfSpanDurationSeconds = 0.5 * spanningDurationSeconds;
            astronomy::PlanetaryOrbitConfiguration midpointConfiguration = epochConfiguration;
            midpointConfiguration.initialEpochAgeSeconds = initialAgeSeconds + halfSpanDurationSeconds;
            const auto firstHalfState =
                astronomy::evaluatePlanetaryAstronomy(epochConfiguration, halfSpanDurationSeconds);
            const auto secondHalfState =
                astronomy::evaluatePlanetaryAstronomy(midpointConfiguration, halfSpanDurationSeconds);
            const auto fullSpanState =
                astronomy::evaluatePlanetaryAstronomy(epochConfiguration, spanningDurationSeconds);
            const double boundarySemigroupError =
                std::abs((firstHalfState.integratedSpinAngleRadians + secondHalfState.integratedSpinAngleRadians) -
                         fullSpanState.integratedSpinAngleRadians) /
                fullSpanState.integratedSpinAngleRadians;
            maximumBoundarySemigroupError = std::max(maximumBoundarySemigroupError, boundarySemigroupError);
        }
    }

    const std::array<double, 2> largeSpanDurationsSeconds{
        100.0e6 * testSecondsPerSiderealYear,
        baseConfiguration.tidalCalibrationHorizonSeconds,
    };
    double maximumLargeSpanRelativeError = 0.0;
    for (const double largeSpanDurationSeconds : largeSpanDurationsSeconds) {
        const auto evaluatedLargeState =
            astronomy::evaluatePlanetaryAstronomy(baseConfiguration, largeSpanDurationSeconds);
        const double normalizedDistancePowerEnd =
            normalizedDistancePowerZero + normalizedDistancePowerRatePerSecond * largeSpanDurationSeconds;
        const double analyticIntegral =
            (13.0 / (14.0 * normalizedDistancePowerRatePerSecond)) *
            (std::pow(normalizedDistancePowerEnd, 14.0 / 13.0) - std::pow(normalizedDistancePowerZero, 14.0 / 13.0));
        const double analyticSpinPhaseRadians =
            (baseConfiguration.presentSiderealAngularVelocityRadiansPerSecond + orbitalAngularMomentumScale) *
                largeSpanDurationSeconds -
            orbitalAngularMomentumScale * analyticIntegral;
        const double largeSpanRelativeError =
            std::abs(evaluatedLargeState.integratedSpinAngleRadians - analyticSpinPhaseRadians) /
            analyticSpinPhaseRadians;
        maximumLargeSpanRelativeError = std::max(maximumLargeSpanRelativeError, largeSpanRelativeError);
    }

    const auto zeroDurationState = astronomy::evaluatePlanetaryAstronomy(baseConfiguration, 0.0);
    astronomy::PlanetaryOrbitConfiguration constantDistanceConfiguration = baseConfiguration;
    constantDistanceConfiguration.initialEarthMoonDistanceMeters =
        constantDistanceConfiguration.presentEarthMoonDistanceMeters;
    const auto constantDistanceState =
        astronomy::evaluatePlanetaryAstronomy(constantDistanceConfiguration, testFullDaySeconds);
    const double expectedConstantDistancePhaseRadians =
        constantDistanceConfiguration.presentSiderealAngularVelocityRadiansPerSecond * testFullDaySeconds;
    astronomy::PlanetaryOrbitConfiguration clampedInitialDistanceConfiguration = baseConfiguration;
    clampedInitialDistanceConfiguration.initialEarthMoonDistanceMeters = 1.0e6;
    const auto clampedInitialDistanceState = astronomy::evaluatePlanetaryAstronomy(
        clampedInitialDistanceConfiguration, baseConfiguration.tidalCalibrationHorizonSeconds);
    const bool edgeCasesValid =
        zeroDurationState.integratedSpinAngleRadians == 0.0 &&
        std::isfinite(constantDistanceState.integratedSpinAngleRadians) &&
        std::abs(constantDistanceState.integratedSpinAngleRadians - expectedConstantDistancePhaseRadians) /
                expectedConstantDistancePhaseRadians <
            1.0e-14 &&
        std::isfinite(clampedInitialDistanceState.integratedSpinAngleRadians) &&
        clampedInitialDistanceState.integratedSpinAngleRadians > 0.0;

    requireSimulationCondition(failureCount,
                               maximumQuadratureRelativeError < 1.0e-14 && maximumBoundaryContinuityError < 1.0e-14 &&
                                   maximumBoundarySemigroupError < 1.0e-14 &&
                                   presentTaylorBoundaryAbsoluteJumpRadians < 1.0e-5 &&
                                   maximumLargeSpanRelativeError < 1.0e-13 && edgeCasesValid,
                               "#139: Tidal rotation integral matches quadrature/analytic references across all "
                               "branches (-2/169 Taylor, small-x expm1, large-x antiderivative)");

    return failureCount;
}

} // namespace derivean::simulation::test
