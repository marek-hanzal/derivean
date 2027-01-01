#include "multiscale-field/RegionalWindAndImpactBasinTests.hpp"

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/EvaluatePlanetaryCirculationWind.hpp"
#include "multiscale-field/fn/EvaluateRegionalField.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>

namespace derivean::engine::test {
namespace {

using namespace multiscaleField;

[[nodiscard]] bool areBitsEqualDouble(double firstValue, double secondValue) noexcept {
    return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
}

[[nodiscard]] bool areVectorsBitwiseEqual(const core::Vector3Double& firstVector,
                                          const core::Vector3Double& secondVector) noexcept {
    return areBitsEqualDouble(firstVector.coordinateX, secondVector.coordinateX) &&
           areBitsEqualDouble(firstVector.coordinateY, secondVector.coordinateY) &&
           areBitsEqualDouble(firstVector.coordinateZ, secondVector.coordinateZ);
}

[[nodiscard]] core::Vector3Double directionFromLatitudeLongitudeDegrees(double latitudeDegrees,
                                                                        double longitudeDegrees) noexcept {
    const double latitudeRadians = latitudeDegrees * (std::numbers::pi / 180.0);
    const double longitudeRadians = longitudeDegrees * (std::numbers::pi / 180.0);
    const double cosineLatitude = std::cos(latitudeRadians);
    return core::normalizeVector(core::Vector3Double{
        cosineLatitude * std::cos(longitudeRadians),
        std::sin(latitudeRadians),
        -cosineLatitude * std::sin(longitudeRadians),
    });
}

[[nodiscard]] bool verifyWindSampleFrameConsistency(const RegionalFieldSample& sample,
                                                    const core::Vector3Double& unitNormal) noexcept {
    const double tangentLength = core::computeVectorLength(sample.prevailingWindTangent);
    const double orthogonalityError = std::abs(core::computeDotProduct(sample.prevailingWindTangent, unitNormal));
    const double eastNorthLengthSquared = sample.prevailingWindEastComponent * sample.prevailingWindEastComponent +
                                          sample.prevailingWindNorthComponent * sample.prevailingWindNorthComponent;
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitNormal, eastTangent, northTangent);
    const core::Vector3Double reconstructed =
        core::addVectors(core::scaleVector(eastTangent, sample.prevailingWindEastComponent),
                         core::scaleVector(northTangent, sample.prevailingWindNorthComponent));
    const double reconstructionError =
        core::computeVectorLength(core::subtractVectors(reconstructed, sample.prevailingWindTangent));
    return std::isfinite(sample.prevailingWindSpeedMetersPerSecond) &&
           sample.prevailingWindSpeedMetersPerSecond >= 0.0 && sample.prevailingWindSpeedMetersPerSecond <= 20.0 &&
           std::abs(tangentLength - 1.0) < 1.0e-12 && orthogonalityError < 1.0e-12 &&
           std::abs(eastNorthLengthSquared - 1.0) < 1.0e-12 && reconstructionError < 1.0e-12;
}

[[nodiscard]] PlanetaryTruthSample makeNeutralWindTruth(const core::Vector3Double& unitNormal,
                                                        double planetaryRotationSign = 1.0) noexcept {
    return PlanetaryTruthSample{
        .elevationAboveSeaLevelMeters = 420.0,
        .surfaceSlopeTangent = 0.008,
        .regionalReliefMeters = 120.0,
        .crustalThicknessMeters = 34'000.0,
        .annualPrecipitationMeters = 0.5,
        .surfaceUnitNormal = unitNormal,
        .planetaryRotationSign = planetaryRotationSign,
    };
}

} // namespace

bool verifyPlanetaryCirculationWindBandsAndPoles() {
    constexpr double planetRadiusMeters = referencePlanetRadiusMeters;

    struct WindBandExpectation {
        const char* label;
        double latitudeDegrees;
        double expectedZonalSign;
        double expectedMeridionalSign;
        double minimumSpeedMetersPerSecond;
        double maximumSpeedMetersPerSecond;
    };

    constexpr std::array<WindBandExpectation, 6U> bandExpectations{{
        {"trades-15N", 15.0, -1.0, -1.0, 5.0, 12.0},
        {"trades-15S", -15.0, -1.0, 1.0, 5.0, 12.0},
        {"westerlies-45N", 45.0, 1.0, 1.0, 9.5, 14.5},
        {"westerlies-45S", -45.0, 1.0, -1.0, 9.5, 14.5},
        {"polar-75N", 75.0, -1.0, -1.0, 4.5, 9.0},
        {"polar-75S", -75.0, -1.0, 1.0, 4.5, 9.0},
    }};

    constexpr std::array<std::uint64_t, 2U> seeds{42U, 1'337U};
    double minimumTradeAzimuthRadians = 10.0;
    double maximumTradeAzimuthRadians = -10.0;

    for (const std::uint64_t seed : seeds) {
        for (const WindBandExpectation& band : bandExpectations) {
            for (int longitudeIndex = 0; longitudeIndex < 12; ++longitudeIndex) {
                const double longitudeDegrees = static_cast<double>(longitudeIndex) * 30.0;
                const core::Vector3Double unitNormal =
                    directionFromLatitudeLongitudeDegrees(band.latitudeDegrees, longitudeDegrees);
                const core::Vector3Double surfacePointMeters = core::scaleVector(unitNormal, planetRadiusMeters);
                const PlanetaryTruthSample truth = makeNeutralWindTruth(unitNormal, 1.0);
                const RegionalFieldSample first = evaluateRegionalField(truth, surfacePointMeters, seed);
                const RegionalFieldSample replay = evaluateRegionalField(truth, surfacePointMeters, seed);

                if (!verifyWindSampleFrameConsistency(first, unitNormal) ||
                    !areVectorsBitwiseEqual(first.prevailingWindTangent, replay.prevailingWindTangent) ||
                    !areBitsEqualDouble(first.prevailingWindEastComponent, replay.prevailingWindEastComponent) ||
                    !areBitsEqualDouble(first.prevailingWindNorthComponent, replay.prevailingWindNorthComponent) ||
                    !areBitsEqualDouble(first.prevailingWindSpeedMetersPerSecond,
                                        replay.prevailingWindSpeedMetersPerSecond)) {
                    std::fprintf(stderr, "[FAIL] RegionalWindTests (%s): frame consistency or determinism failed\n",
                                 band.label);
                    return false;
                }
                if (first.prevailingWindEastComponent * band.expectedZonalSign <= 0.5 ||
                    first.prevailingWindNorthComponent * band.expectedMeridionalSign <= 0.1 ||
                    first.prevailingWindSpeedMetersPerSecond < band.minimumSpeedMetersPerSecond ||
                    first.prevailingWindSpeedMetersPerSecond > band.maximumSpeedMetersPerSecond) {
                    std::fprintf(stderr,
                                 "[FAIL] RegionalWindTests (%s lon=%.0f seed=%llu): east=%.3f north=%.3f speed=%.2f\n",
                                 band.label, longitudeDegrees, static_cast<unsigned long long>(seed),
                                 first.prevailingWindEastComponent, first.prevailingWindNorthComponent,
                                 first.prevailingWindSpeedMetersPerSecond);
                    return false;
                }
                if (seed == 42U && band.latitudeDegrees == 15.0) {
                    const double azimuthRadians =
                        std::atan2(first.prevailingWindNorthComponent, first.prevailingWindEastComponent);
                    minimumTradeAzimuthRadians = std::min(minimumTradeAzimuthRadians, azimuthRadians);
                    maximumTradeAzimuthRadians = std::max(maximumTradeAzimuthRadians, azimuthRadians);
                }

                // Retrograde rotation flips zonal Coriolis deflection while preserving thermally driven overturning.
                const PlanetaryTruthSample retrogradeTruth = makeNeutralWindTruth(unitNormal, -1.0);
                const RegionalFieldSample retrograde = evaluateRegionalField(retrogradeTruth, surfacePointMeters, seed);
                if (!verifyWindSampleFrameConsistency(retrograde, unitNormal) ||
                    retrograde.prevailingWindEastComponent * (-band.expectedZonalSign) <= 0.5 ||
                    retrograde.prevailingWindNorthComponent * band.expectedMeridionalSign <= 0.1) {
                    std::fprintf(stderr, "[FAIL] RegionalWindTests (%s): retrograde Coriolis reversal failed\n",
                                 band.label);
                    return false;
                }
            }
        }
    }

    // Verify planetary-scale Rossby wave deflection modulates azimuth across longitudes and varies with planetSeed.
    const core::Vector3Double referenceProbe = directionFromLatitudeLongitudeDegrees(45.0, 20.0);
    const RegionalFieldSample seedFortyTwo = evaluateRegionalField(
        makeNeutralWindTruth(referenceProbe), core::scaleVector(referenceProbe, planetRadiusMeters), 42U);
    const RegionalFieldSample seedAlternate = evaluateRegionalField(
        makeNeutralWindTruth(referenceProbe), core::scaleVector(referenceProbe, planetRadiusMeters), 9'001U);
    if ((maximumTradeAzimuthRadians - minimumTradeAzimuthRadians) < 0.05 ||
        areVectorsBitwiseEqual(seedFortyTwo.prevailingWindTangent, seedAlternate.prevailingWindTangent)) {
        std::fprintf(stderr, "[FAIL] RegionalWindTests: Rossby wave longitudinal or seed modulation missing\n");
        return false;
    }

    // Pole safety & smooth polar decay: exact +-90 deg must have zero NaN/Inf, exact orthogonality, and decayed speed.
    const std::array<core::Vector3Double, 4U> polarProbes{{
        {0.0, 1.0, 0.0},
        {0.0, -1.0, 0.0},
        directionFromLatitudeLongitudeDegrees(89.99, 35.0),
        directionFromLatitudeLongitudeDegrees(-89.99, 145.0),
    }};
    const core::Vector3Double probeSeventyFive = directionFromLatitudeLongitudeDegrees(75.0, 0.0);
    const core::Vector3Double probeEightyFive = directionFromLatitudeLongitudeDegrees(85.0, 0.0);
    const RegionalFieldSample polarSeventyFive = evaluateRegionalField(
        makeNeutralWindTruth(probeSeventyFive), core::scaleVector(probeSeventyFive, planetRadiusMeters), 42U);
    const RegionalFieldSample polarEightyFive = evaluateRegionalField(
        makeNeutralWindTruth(probeEightyFive), core::scaleVector(probeEightyFive, planetRadiusMeters), 42U);
    for (const core::Vector3Double& poleNormal : polarProbes) {
        const RegionalFieldSample poleSample = evaluateRegionalField(
            makeNeutralWindTruth(poleNormal), core::scaleVector(poleNormal, planetRadiusMeters), 42U);
        if (!verifyWindSampleFrameConsistency(poleSample, poleNormal) ||
            !(poleSample.prevailingWindSpeedMetersPerSecond < 0.35) ||
            !(poleSample.prevailingWindSpeedMetersPerSecond < polarEightyFive.prevailingWindSpeedMetersPerSecond) ||
            !(polarEightyFive.prevailingWindSpeedMetersPerSecond <
              polarSeventyFive.prevailingWindSpeedMetersPerSecond)) {
            std::fprintf(
                stderr, "[FAIL] RegionalWindTests: pole safety or polar decay failed (pole=%.3f 85=%.3f 75=%.3f)\n",
                poleSample.prevailingWindSpeedMetersPerSecond, polarEightyFive.prevailingWindSpeedMetersPerSecond,
                polarSeventyFive.prevailingWindSpeedMetersPerSecond);
            return false;
        }
    }

    std::printf("  [multiscale-field] planetary wind bands PASS | 15N/45N/75N/90N speeds=%.2f/%.2f/%.2f/%.3f m/s\n",
                evaluatePlanetaryCirculationWind(directionFromLatitudeLongitudeDegrees(15.0, 0.0), 42U)
                    .prevailingWindSpeedMetersPerSecond,
                evaluatePlanetaryCirculationWind(directionFromLatitudeLongitudeDegrees(45.0, 0.0), 42U)
                    .prevailingWindSpeedMetersPerSecond,
                polarSeventyFive.prevailingWindSpeedMetersPerSecond,
                evaluatePlanetaryCirculationWind({0.0, 1.0, 0.0}, 42U).prevailingWindSpeedMetersPerSecond);
    return true;
}

} // namespace derivean::engine::test
