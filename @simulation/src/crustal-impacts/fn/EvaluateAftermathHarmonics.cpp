#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalImpacts {

std::uint64_t computeImmutableBirthMorphologySeed(const core::Vector3Double& birthDirectionUnit, double rimRadiusMeters,
                                                  double impactAngleRadians, double impactAzimuthRadians) noexcept {
    std::uint64_t state =
        static_cast<std::uint64_t>(detail::canonicalFloatBits(static_cast<float>(birthDirectionUnit.coordinateX))) |
        (static_cast<std::uint64_t>(detail::canonicalFloatBits(static_cast<float>(birthDirectionUnit.coordinateY)))
         << 32U);
    state = advanceDeterministicImpactHash(state ^ static_cast<std::uint64_t>(detail::canonicalFloatBits(
                                                       static_cast<float>(birthDirectionUnit.coordinateZ))));
    state = advanceDeterministicImpactHash(
        state ^
        (static_cast<std::uint64_t>(detail::canonicalFloatBits(static_cast<float>(rimRadiusMeters))) |
         (static_cast<std::uint64_t>(detail::canonicalFloatBits(static_cast<float>(impactAzimuthRadians))) << 32U)));
    const std::uint64_t hashed = advanceDeterministicImpactHash(
        state ^ static_cast<std::uint64_t>(detail::canonicalFloatBits(static_cast<float>(impactAngleRadians))));
    return hashed == 0U ? 0x9E3779B97F4A7C15ULL : hashed;
}

std::uint64_t computeCraterAftermathSeed(const ImpactCraterRecord& crater) noexcept {
    if (crater.morphologySeed != 0U) {
        return crater.morphologySeed;
    }
    std::uint64_t state = static_cast<std::uint64_t>(detail::canonicalFloatBits(crater.rimRadiusMeters)) |
                          (static_cast<std::uint64_t>(detail::canonicalFloatBits(crater.excavationDepthMeters)) << 32U);
    state = advanceDeterministicImpactHash(
        state ^ (static_cast<std::uint64_t>(detail::canonicalFloatBits(crater.rimHeightMeters)) |
                 (static_cast<std::uint64_t>(detail::canonicalFloatBits(crater.centralUpliftHeightMeters)) << 32U)));
    return advanceDeterministicImpactHash(
        state ^ static_cast<std::uint64_t>(detail::canonicalFloatBits(crater.impactAngleRadians)));
}

void evaluateAngularCleavedBlockKernel(double normalizedX, double normalizedY, double coreRadiusFraction,
                                       std::uint64_t blockSeed, double& heightFactorOut,
                                       double& rockInteriorOut) noexcept {
    heightFactorOut = 0.0;
    rockInteriorOut = 0.0;
    const double radiusSquared = normalizedX * normalizedX + normalizedY * normalizedY;
    if (!(radiusSquared < 1.0) || !(coreRadiusFraction > 0.0) || !(coreRadiusFraction <= 0.46)) {
        return;
    }

    // Evenly spaced base slots {0, 6, 13, 19, 26} + 1-slot jitter cap maximum adjacent plane gap at 90 deg,
    // guaranteeing D(theta) >= 0.94 * (0.84 * cos(45 deg)) + 0.06 = 0.6183 and edgeRadius <= 0.46 / 0.6183 = 0.744
    // < 1.0 for every possible seed.
    constexpr std::array<std::size_t, 5U> basePlaneOffsets{0U, 6U, 13U, 19U, 26U};
    constexpr double polygonWeight = 0.94;
    constexpr double circularWeight = 1.0 - polygonWeight;
    constexpr double shoulderCoordinate = 0.36;
    constexpr double upperFacetSlope = 0.50;
    constexpr double shoulderHeight = 1.0 - upperFacetSlope * shoulderCoordinate;
    constexpr double inverseFlankSpan = 1.0 / (1.0 - shoulderCoordinate);
    constexpr double roofTiltAmplitude = 0.32;
    const std::size_t baseSlot = static_cast<std::size_t>(blockSeed & 31ULL);
    std::array<std::size_t, 5U> planeSlots{};
    std::array<double, 5U> facetScales{};
    double polygonDistance = 0.0;
    for (std::size_t planeIndex = 0U; planeIndex < 5U; ++planeIndex) {
        const std::size_t jitter = static_cast<std::size_t>((blockSeed >> (5U + planeIndex)) & 1ULL);
        const std::size_t slot = (baseSlot + basePlaneOffsets[planeIndex] + jitter) & 31ULL;
        planeSlots[planeIndex] = slot;
        facetScales[planeIndex] = 0.84 + 0.10 * static_cast<double>((blockSeed >> (16U + 2U * planeIndex)) & 3ULL);
        const double projection =
            normalizedX * detail::unitCirclePhaseCosines[slot] + normalizedY * detail::unitCirclePhaseSines[slot];
        polygonDistance = std::max(polygonDistance, projection * facetScales[planeIndex]);
    }

    const std::size_t tiltSlot = static_cast<std::size_t>((blockSeed >> 28U) & 31ULL);
    const double tiltCosine = detail::unitCirclePhaseCosines[tiltSlot];
    const double tiltSine = detail::unitCirclePhaseSines[tiltSlot];

    const double circularDistance = std::sqrt(radiusSquared);
    const double blendedDistance = polygonWeight * polygonDistance + circularWeight * circularDistance;
    const double inverseCoreRadiusFraction = 1.0 / coreRadiusFraction;
    const double normalizedCoreCoordinate = blendedDistance * inverseCoreRadiusFraction;

    double rockBody = 0.0;
    if (normalizedCoreCoordinate < 1.0) {
        const double cleavedProfile = normalizedCoreCoordinate <= shoulderCoordinate
                                          ? (1.0 - upperFacetSlope * normalizedCoreCoordinate)
                                          : (shoulderHeight * (1.0 - normalizedCoreCoordinate) * inverseFlankSpan);
        const double roofTilt = (normalizedX * tiltCosine + normalizedY * tiltSine) * inverseCoreRadiusFraction;
        rockBody = cleavedProfile * (1.0 + roofTiltAmplitude * roofTilt);
        rockInteriorOut = std::clamp(1.55 * (1.0 - normalizedCoreCoordinate), 0.0, 1.0);
    }

    // Pure-function thread-local memoization for the 128-ray per-seed collarRatio quadrature (adjacent chunk/tile
    // vertices hit the same boulder seed >95% of the time; deterministic across threads and replay).
    struct CleavedBlockCollarCacheEntry {
        std::uint64_t seedBits = 0U;
        double coreRadiusFraction = 0.0;
        double collarRatio = 0.0;
        bool valid = false;
    };

    constexpr std::size_t collarCacheSlots = 16U;
    thread_local std::array<CleavedBlockCollarCacheEntry, collarCacheSlots> collarCache{};
    const std::uint64_t relevantSeedBits = blockSeed & 0x00000001FFFFFFFFULL;
    const std::size_t cacheIndex =
        static_cast<std::size_t>((relevantSeedBits ^ (relevantSeedBits >> 11U)) & (collarCacheSlots - 1U));
    auto& cacheEntry = collarCache[cacheIndex];

    double collarRatio = 0.0;
    if (cacheEntry.valid && cacheEntry.seedBits == relevantSeedBits &&
        cacheEntry.coreRadiusFraction == coreRadiusFraction) {
        collarRatio = cacheEntry.collarRatio;
    } else {
        // Exact per-seed 128-ray polar quadrature of the 2-segment planar cleaved profile:
        //   M_0 = integral_0^1 f(s) s ds,  M_1 = integral_0^1 f(s) s^2 ds,
        // balanced against outer collar integral_0^1 (1 - s^2)^2 s ds = 1/6.
        // Sub-steps (0, 2.8125, 5.625, 8.4375 deg) rotate each 32-step table direction without runtime trig calls.
        constexpr std::array<double, 4U> subStepCosines{
            1.0,
            0.9987954562051724,
            0.9951847266721969,
            0.9891765099647810,
        };
        constexpr std::array<double, 4U> subStepSines{
            0.0,
            0.049067674327418015,
            0.0980171403295606,
            0.14673047445536175,
        };
        constexpr double shoulderSquared = shoulderCoordinate * shoulderCoordinate;
        constexpr double shoulderCubed = shoulderSquared * shoulderCoordinate;
        constexpr double shoulderFourth = shoulderSquared * shoulderSquared;
        constexpr double radialUniformMoment =
            (0.5 * shoulderSquared - (upperFacetSlope / 3.0) * shoulderCubed) +
            shoulderHeight * (1.0 - shoulderCoordinate) * (1.0 + 2.0 * shoulderCoordinate) / 6.0;
        constexpr double radialLinearMoment = (shoulderCubed / 3.0 - 0.25 * upperFacetSlope * shoulderFourth) +
                                              shoulderHeight * (1.0 - shoulderCoordinate) *
                                                  (1.0 + 2.0 * shoulderCoordinate + 3.0 * shoulderSquared) / 12.0;
        const double coreRadiusSquared = coreRadiusFraction * coreRadiusFraction;
        double rockIntegralSum = 0.0;
        for (std::size_t baseRaySlot = 0U; baseRaySlot < 32U; ++baseRaySlot) {
            const double baseCosine = detail::unitCirclePhaseCosines[baseRaySlot];
            const double baseSine = detail::unitCirclePhaseSines[baseRaySlot];
            for (std::size_t subStep = 0U; subStep < 4U; ++subStep) {
                const double rayCosine = baseCosine * subStepCosines[subStep] - baseSine * subStepSines[subStep];
                const double raySine = baseSine * subStepCosines[subStep] + baseCosine * subStepSines[subStep];
                double rayPolygon = 0.0;
                for (std::size_t planeIndex = 0U; planeIndex < 5U; ++planeIndex) {
                    const std::size_t planeSlot = planeSlots[planeIndex];
                    const double projection = rayCosine * detail::unitCirclePhaseCosines[planeSlot] +
                                              raySine * detail::unitCirclePhaseSines[planeSlot];
                    rayPolygon = std::max(rayPolygon, projection * facetScales[planeIndex]);
                }
                const double inverseRayDistance = 1.0 / (polygonWeight * rayPolygon + circularWeight);
                const double tiltProjection = rayCosine * tiltCosine + raySine * tiltSine;
                rockIntegralSum += (inverseRayDistance * inverseRayDistance) *
                                   (radialUniformMoment +
                                    radialLinearMoment * (roofTiltAmplitude * tiltProjection * inverseRayDistance));
            }
        }
        collarRatio = (6.0 / 128.0) * coreRadiusSquared * rockIntegralSum;
        cacheEntry = CleavedBlockCollarCacheEntry{
            .seedBits = relevantSeedBits,
            .coreRadiusFraction = coreRadiusFraction,
            .collarRatio = collarRatio,
            .valid = true,
        };
    }

    const double outerDelta = 1.0 - radiusSquared;
    const double outerCollar = outerDelta * outerDelta;
    heightFactorOut = (rockBody - collarRatio * outerCollar) / std::max(1.0 - collarRatio, 0.25);
}

} // namespace derivean::simulation::crustalImpacts
