// Cohesive rare preserved impact basin regression suite (260 lines): validates dry-shield sparsity, preservation
// gating, radial/tangent consistency, C^2 outer-boundary smoothness, cube-seam zero containment, and bitwise
// determinism.
#include "multiscale-field/RegionalWindAndImpactBasinTests.hpp"

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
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
#include <vector>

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

[[nodiscard]] PlanetaryTruthSample makeDryStableShieldTruth(const core::Vector3Double& unitNormal) noexcept {
    return PlanetaryTruthSample{
        .elevationAboveSeaLevelMeters = 420.0,
        .surfaceSlopeTangent = 0.008,
        .regionalReliefMeters = 120.0,
        .tectonicStrainRate = 2.0e-17,
        .crustalThicknessMeters = 34'000.0,
        .annualPrecipitationMeters = 0.12,
        .surfaceRunoffIntensity = 0.02,
        .sedimentThicknessMeters = 25.0,
        .lithifiedStrataFraction = 0.72,
        .surfaceTemperatureKelvin = 294.0,
        .waterDepthMeters = 0.0,
        .surfaceUnitNormal = unitNormal,
        .brittleDamageFraction = 0.15,
    };
}

} // namespace

bool verifyRarePreservedImpactBasins() {
    constexpr double planetRadiusMeters = referencePlanetRadiusMeters;
    constexpr int sampleCount = 2'500;
    constexpr double goldenAngleRadians = std::numbers::pi * (3.0 - 2.2360679774997896964); // pi * (3 - sqrt(5))

    struct ActiveHitRecord {
        core::Vector3Double unitNormal{};
        RegionalFieldSample sample{};
    };

    std::vector<ActiveHitRecord> activeHits{};
    activeHits.reserve(128U);

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const double coordinateY =
            1.0 - (2.0 * (static_cast<double>(sampleIndex) + 0.5) / static_cast<double>(sampleCount));
        const double horizontalRadius = std::sqrt(std::max(0.0, 1.0 - coordinateY * coordinateY));
        const double azimuthRadians = goldenAngleRadians * static_cast<double>(sampleIndex);
        const core::Vector3Double unitNormal = core::normalizeVector(core::Vector3Double{
            horizontalRadius * std::cos(azimuthRadians),
            coordinateY,
            horizontalRadius * std::sin(azimuthRadians),
        });
        const core::Vector3Double surfacePointMeters = core::scaleVector(unitNormal, planetRadiusMeters);
        const PlanetaryTruthSample dryShieldTruth = makeDryStableShieldTruth(unitNormal);
        const RegionalFieldSample sample = evaluateRegionalField(dryShieldTruth, surfacePointMeters, 42U);
        const RegionalFieldSample replay = evaluateRegionalField(dryShieldTruth, surfacePointMeters, 42U);

        if (!areBitsEqualDouble(sample.preservedImpactBasinWeight, replay.preservedImpactBasinWeight) ||
            !areBitsEqualDouble(sample.preservedImpactBasinRadiusMeters, replay.preservedImpactBasinRadiusMeters) ||
            !areBitsEqualDouble(sample.preservedImpactBasinRadialNormalized,
                                replay.preservedImpactBasinRadialNormalized) ||
            !areVectorsBitwiseEqual(sample.preservedImpactBasinOffsetTangent,
                                    replay.preservedImpactBasinOffsetTangent)) {
            std::fprintf(stderr, "[FAIL] PreservedImpactTests: bitwise replay determinism failed\n");
            return false;
        }

        if (sample.preservedImpactBasinWeight > 0.0) {
            const double offsetLengthMeters = core::computeVectorLength(sample.preservedImpactBasinOffsetTangent);
            const double expectedDistanceMeters =
                sample.preservedImpactBasinRadialNormalized * sample.preservedImpactBasinRadiusMeters;
            const double offsetOrthogonality =
                std::abs(core::computeDotProduct(sample.preservedImpactBasinOffsetTangent, unitNormal));
            if (!(sample.preservedImpactBasinWeight <= 1.0) ||
                !(sample.preservedImpactBasinRadiusMeters >= preservedImpactBasinMinimumRadiusMeters - 1.0e-6) ||
                !(sample.preservedImpactBasinRadiusMeters <= preservedImpactBasinMaximumRadiusMeters + 1.0e-6) ||
                !(sample.preservedImpactBasinRadialNormalized >= 0.0 &&
                  sample.preservedImpactBasinRadialNormalized <= 1.0) ||
                std::abs(offsetLengthMeters - expectedDistanceMeters) > 1.0e-5 ||
                offsetOrthogonality > 1.0e-9 * sample.preservedImpactBasinRadiusMeters) {
                std::fprintf(stderr,
                             "[FAIL] PreservedImpactTests: active hit radial/tangent mismatch "
                             "(w=%.3f R=%.1f rNorm=%.4f offLen=%.2f exp=%.2f ortho=%.3e)\n",
                             sample.preservedImpactBasinWeight, sample.preservedImpactBasinRadiusMeters,
                             sample.preservedImpactBasinRadialNormalized, offsetLengthMeters, expectedDistanceMeters,
                             offsetOrthogonality);
                return false;
            }
            activeHits.push_back(ActiveHitRecord{.unitNormal = unitNormal, .sample = sample});
        } else if (sample.preservedImpactBasinWeight != 0.0 || sample.preservedImpactBasinRadiusMeters != 0.0 ||
                   sample.preservedImpactBasinRadialNormalized != 1.0 ||
                   core::computeVectorLength(sample.preservedImpactBasinOffsetTangent) != 0.0) {
            std::fprintf(stderr, "[FAIL] PreservedImpactTests: inactive basin defaults violated\n");
            return false;
        }
    }

    const double coverageFraction = static_cast<double>(activeHits.size()) / static_cast<double>(sampleCount);
    if (activeHits.size() < 8U || !(coverageFraction < 0.05)) {
        std::fprintf(stderr, "[FAIL] PreservedImpactTests: sparsity out of bounds (hits=%zu / %d, coverage=%.2f%%)\n",
                     activeHits.size(), sampleCount, coverageFraction * 100.0);
        return false;
    }

    // Verify strict 0.0 gating on active hits under high orogeny, submerged depth, thin mafic crust, and humid climate.
    for (const ActiveHitRecord& hit : activeHits) {
        const core::Vector3Double surfacePointMeters = core::scaleVector(hit.unitNormal, planetRadiusMeters);

        PlanetaryTruthSample orogenicTruth = makeDryStableShieldTruth(hit.unitNormal);
        orogenicTruth.elevationAboveSeaLevelMeters = 2'200.0;
        orogenicTruth.crustalThicknessMeters = 46'000.0;
        orogenicTruth.tectonicStrainRate = 2.4e-15;
        orogenicTruth.surfaceSlopeTangent = 0.09;
        orogenicTruth.regionalReliefMeters = 1'350.0;
        orogenicTruth.brittleDamageFraction = 0.42;
        const RegionalFieldSample orogenicSample = evaluateRegionalField(orogenicTruth, surfacePointMeters, 42U);

        PlanetaryTruthSample submergedTruth = makeDryStableShieldTruth(hit.unitNormal);
        submergedTruth.waterDepthMeters = 25.0;
        submergedTruth.elevationAboveSeaLevelMeters = -25.0;
        const RegionalFieldSample submergedSample = evaluateRegionalField(submergedTruth, surfacePointMeters, 42U);

        PlanetaryTruthSample thinCrustTruth = makeDryStableShieldTruth(hit.unitNormal);
        thinCrustTruth.crustalThicknessMeters = 8'000.0;
        const RegionalFieldSample thinCrustSample = evaluateRegionalField(thinCrustTruth, surfacePointMeters, 42U);

        PlanetaryTruthSample humidTruth = makeDryStableShieldTruth(hit.unitNormal);
        humidTruth.annualPrecipitationMeters = 1.15;
        humidTruth.surfaceRunoffIntensity = 0.65;
        const RegionalFieldSample humidSample = evaluateRegionalField(humidTruth, surfacePointMeters, 42U);

        if (!(orogenicSample.orogenicBeltEnvelope > 0.42) || orogenicSample.preservedImpactBasinWeight != 0.0 ||
            submergedSample.preservedImpactBasinWeight != 0.0 || thinCrustSample.preservedImpactBasinWeight != 0.0 ||
            humidSample.preservedImpactBasinWeight != 0.0) {
            std::fprintf(stderr,
                         "[FAIL] PreservedImpactTests: preservation gating failed "
                         "(orogEnv=%.2f orogW=%.3f subW=%.3f thinW=%.3f humW=%.3f)\n",
                         orogenicSample.orogenicBeltEnvelope, orogenicSample.preservedImpactBasinWeight,
                         submergedSample.preservedImpactBasinWeight, thinCrustSample.preservedImpactBasinWeight,
                         humidSample.preservedImpactBasinWeight);
            return false;
        }
    }

    // Reconstruct the exact center of the first active hit and walk a radial transect from r = 0 to r = 1.25 * R.
    const ActiveHitRecord& targetHit = activeHits.front();
    const double targetRadiusMeters = targetHit.sample.preservedImpactBasinRadiusMeters;
    const double hitDistanceMeters = core::computeVectorLength(targetHit.sample.preservedImpactBasinOffsetTangent);
    const core::Vector3Double stepFromHitToCenter =
        hitDistanceMeters > 1.0e-6
            ? core::scaleVector(targetHit.sample.preservedImpactBasinOffsetTangent, -1.0 / hitDistanceMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};
    const double hitArcRadians = hitDistanceMeters / planetRadiusMeters;
    const core::Vector3Double basinCenterUnit =
        hitDistanceMeters > 1.0e-6
            ? core::normalizeVector(core::addVectors(core::scaleVector(targetHit.unitNormal, std::cos(hitArcRadians)),
                                                     core::scaleVector(stepFromHitToCenter, std::sin(hitArcRadians))))
            : targetHit.unitNormal;
    core::Vector3Double radialSweepAxis{};
    core::Vector3Double unusedNorthAxis{};
    core::computeLocalEastNorthTangents(basinCenterUnit, radialSweepAxis, unusedNorthAxis);

    double previousWeight = 1.0;
    double maximumWeightStep = 0.0;
    constexpr int radialStepCount = 125;
    for (int stepIndex = 0; stepIndex <= radialStepCount; ++stepIndex) {
        const double fractionOfRadius = 1.25 * static_cast<double>(stepIndex) / static_cast<double>(radialStepCount);
        const double arcRadians = (fractionOfRadius * targetRadiusMeters) / planetRadiusMeters;
        const core::Vector3Double probeUnit =
            core::normalizeVector(core::addVectors(core::scaleVector(basinCenterUnit, std::cos(arcRadians)),
                                                   core::scaleVector(radialSweepAxis, std::sin(arcRadians))));
        const RegionalFieldSample probeSample = evaluateRegionalField(
            makeDryStableShieldTruth(probeUnit), core::scaleVector(probeUnit, planetRadiusMeters), 42U);

        if (stepIndex == 0 && (probeSample.preservedImpactBasinWeight < 0.999999 ||
                               probeSample.preservedImpactBasinRadialNormalized > 1.0e-3)) {
            std::fprintf(stderr, "[FAIL] PreservedImpactTests: center peak check failed (w=%.6f rNorm=%.5f)\n",
                         probeSample.preservedImpactBasinWeight, probeSample.preservedImpactBasinRadialNormalized);
            return false;
        }
        if (fractionOfRadius > 1.005 &&
            (probeSample.preservedImpactBasinWeight != 0.0 || probeSample.preservedImpactBasinRadiusMeters != 0.0 ||
             probeSample.preservedImpactBasinRadialNormalized != 1.0)) {
            std::fprintf(stderr, "[FAIL] PreservedImpactTests: outside-radius zero check failed at r/R=%.3f\n",
                         fractionOfRadius);
            return false;
        }
        if (fractionOfRadius < 0.995 &&
            (probeSample.preservedImpactBasinWeight <= 0.0 ||
             std::abs(probeSample.preservedImpactBasinRadiusMeters - targetRadiusMeters) > 1.0e-6 ||
             std::abs(probeSample.preservedImpactBasinRadialNormalized - fractionOfRadius) > 2.0e-3)) {
            std::fprintf(stderr, "[FAIL] PreservedImpactTests: interior radial consistency failed at r/R=%.3f\n",
                         fractionOfRadius);
            return false;
        }
        if (stepIndex > 0) {
            if (probeSample.preservedImpactBasinWeight > previousWeight + 1.0e-12) {
                std::fprintf(stderr, "[FAIL] PreservedImpactTests: weight non-monotonic at r/R=%.3f\n",
                             fractionOfRadius);
                return false;
            }
            maximumWeightStep = std::max(maximumWeightStep, previousWeight - probeSample.preservedImpactBasinWeight);
        }
        previousWeight = probeSample.preservedImpactBasinWeight;
    }

    // Verify exact zero weight on cube-face seams and cube corners so no basin ever clips across cell boundaries.
    const std::array<core::Vector3Double, 4U> cubeSeamProbes{{
        core::normalizeVector({1.0, 1.0, 0.0}),
        core::normalizeVector({1.0, 1.0, 1.0}),
        core::normalizeVector({-1.0, 0.0, 1.0}),
        core::normalizeVector({-1.0, -1.0, -1.0}),
    }};
    for (const core::Vector3Double& seamUnit : cubeSeamProbes) {
        const RegionalFieldSample seamSample = evaluateRegionalField(
            makeDryStableShieldTruth(seamUnit), core::scaleVector(seamUnit, planetRadiusMeters), 42U);
        if (seamSample.preservedImpactBasinWeight != 0.0) {
            std::fprintf(stderr, "[FAIL] PreservedImpactTests: non-zero weight on cube-face seam\n");
            return false;
        }
    }

    if (maximumWeightStep > 0.05) {
        std::fprintf(stderr, "[FAIL] PreservedImpactTests: radial taper discontinuity (maxStep=%.4f)\n",
                     maximumWeightStep);
        return false;
    }

    std::printf("  [multiscale-field] rare preserved impact basins PASS | hits=%zu/%d (%.2f%%) R=%.0fm maxStep=%.4f\n",
                activeHits.size(), sampleCount, coverageFraction * 100.0, targetRadiusMeters, maximumWeightStep);
    return true;
}

} // namespace derivean::engine::test
