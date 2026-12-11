#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::test {

int runTidalDeepEpochPrecisionTests() {
    int failureCount = 0;

    // 100-digit decimal reference over exact IEEE 754 binary inputs at 4.50 Gyr sidereal calibration and +-8 adjacent
    // doubles.
    auto baseConfiguration = circularOrbit();
    baseConfiguration.tidalCalibrationHorizonSeconds = 4.50e9 * 365.25636 * 86400.0;
    constexpr double referenceHorizonPhaseIntegerRadians = 13962164103125.0;
    constexpr double referenceHorizonPhaseFractionalRadians = 0.10354825085266333167;
    constexpr double referenceHorizonSubsolarWestModuloTwoPiRadians = -2.64059991078486740453;
    constexpr double referenceHorizonOrbitalLongitudeModuloTwoPiRadians = -0.00000043535382536831;
    const math::Vector3Double referenceHorizonSunDirectionUnit{
        -0.87710618326902245,
        -1.7317386844669308e-07,
        -0.48029651598904827,
    };

    const double horizonSeconds = baseConfiguration.tidalCalibrationHorizonSeconds;
    std::array<double, 17> deepEpochTimestampsSeconds{};
    deepEpochTimestampsSeconds[8] = horizonSeconds;
    for (std::size_t offset = 1U; offset <= 8U; ++offset) {
        deepEpochTimestampsSeconds[8U - offset] = std::nextafter(deepEpochTimestampsSeconds[9U - offset], 0.0);
        deepEpochTimestampsSeconds[8U + offset] =
            std::nextafter(deepEpochTimestampsSeconds[7U + offset], std::numeric_limits<double>::infinity());
    }

    const double cosineObliquity = std::cos(baseConfiguration.fixedSolarOrbit->axialObliquityRadians);
    const double sineObliquity = std::sin(baseConfiguration.fixedSolarOrbit->axialObliquityRadians);
    const double orbitalAngularRateRadiansPerSecond = testTwoPiRadians / baseConfiguration.orbitalPeriodSeconds;
    const double horizonReferenceRightAscensionModuloTwoPi =
        std::atan2(cosineObliquity * std::sin(referenceHorizonOrbitalLongitudeModuloTwoPiRadians),
                   std::cos(referenceHorizonOrbitalLongitudeModuloTwoPiRadians));

    double maximumDeepEpochAbsolutePhaseErrorRadians = 0.0;
    double maximumDeepEpochAdjacentIncrementErrorRadians = 0.0;
    double maximumDeepEpochSunDirectionErrorRadians = 0.0;
    double previousSignedPhaseErrorRadians = 0.0;
    bool hasPreviousDeepEpochSample = false;

    for (std::size_t sampleIndex = 0U; sampleIndex < deepEpochTimestampsSeconds.size(); ++sampleIndex) {
        const double sampleTimestampSeconds = deepEpochTimestampsSeconds[sampleIndex];
        const double deltaFromHorizonSeconds = sampleTimestampSeconds - horizonSeconds;
        const auto sampleAstronomyState =
            astronomy::evaluatePlanetaryAstronomy(baseConfiguration, sampleTimestampSeconds);

        const double exactPhaseIncrementFromHorizonRadians =
            deltaFromHorizonSeconds * baseConfiguration.presentSiderealAngularVelocityRadiansPerSecond;
        const double signedPhaseErrorRadians =
            (sampleAstronomyState.integratedSpinAngleRadians - referenceHorizonPhaseIntegerRadians) -
            (referenceHorizonPhaseFractionalRadians + exactPhaseIncrementFromHorizonRadians);
        maximumDeepEpochAbsolutePhaseErrorRadians =
            std::max(maximumDeepEpochAbsolutePhaseErrorRadians, std::abs(signedPhaseErrorRadians));

        if (hasPreviousDeepEpochSample) {
            const double adjacentIncrementErrorRadians =
                std::abs(signedPhaseErrorRadians - previousSignedPhaseErrorRadians);
            maximumDeepEpochAdjacentIncrementErrorRadians =
                std::max(maximumDeepEpochAdjacentIncrementErrorRadians, adjacentIncrementErrorRadians);
        }
        previousSignedPhaseErrorRadians = signedPhaseErrorRadians;
        hasPreviousDeepEpochSample = true;

        const double sampleOrbitalLongitudeModuloTwoPi = referenceHorizonOrbitalLongitudeModuloTwoPiRadians +
                                                         orbitalAngularRateRadiansPerSecond * deltaFromHorizonSeconds;
        const double sampleReferenceRightAscensionModuloTwoPi = std::atan2(
            cosineObliquity * std::sin(sampleOrbitalLongitudeModuloTwoPi), std::cos(sampleOrbitalLongitudeModuloTwoPi));
        const double sampleReferenceSubsolarWestRadians =
            referenceHorizonSubsolarWestModuloTwoPiRadians + exactPhaseIncrementFromHorizonRadians -
            (sampleReferenceRightAscensionModuloTwoPi - horizonReferenceRightAscensionModuloTwoPi);
        const double sampleReferenceSineDeclination = sineObliquity * std::sin(sampleOrbitalLongitudeModuloTwoPi);
        const double sampleReferenceCosineDeclination =
            std::sqrt(std::max(0.0, 1.0 - sampleReferenceSineDeclination * sampleReferenceSineDeclination));
        const math::Vector3Double sampleReferenceSunDirectionUnit =
            (sampleIndex == 8U) ? referenceHorizonSunDirectionUnit
                                : math::normalizeVector(math::Vector3Double{
                                      sampleReferenceCosineDeclination * std::cos(sampleReferenceSubsolarWestRadians),
                                      sampleReferenceSineDeclination,
                                      sampleReferenceCosineDeclination * std::sin(sampleReferenceSubsolarWestRadians),
                                  });
        const double sampleSunDirectionErrorRadians = std::acos(
            std::clamp(math::computeDotProduct(sampleAstronomyState.sunDirectionUnit, sampleReferenceSunDirectionUnit),
                       -1.0, 1.0));
        maximumDeepEpochSunDirectionErrorRadians =
            std::max(maximumDeepEpochSunDirectionErrorRadians, sampleSunDirectionErrorRadians);
    }

    requireSimulationCondition(failureCount,
                               maximumDeepEpochAbsolutePhaseErrorRadians < 0.006 &&
                                   maximumDeepEpochAdjacentIncrementErrorRadians < 0.008 &&
                                   maximumDeepEpochSunDirectionErrorRadians < 0.007,
                               "#139: 4.5 Gyr deep-epoch absolute phase, adjacent-double smoothness, and Sun direction "
                               "match 100-digit reference");

    return failureCount;
}

} // namespace derivean::simulation::test
