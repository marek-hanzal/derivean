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
    // guaranteeing D(theta) >= 0.6903 and edgeRadius <= 0.46 / 0.6903 = 0.666 < 1.0 for every possible seed.
    constexpr std::array<std::size_t, 5U> basePlaneOffsets{0U, 6U, 13U, 19U, 26U};
    const std::size_t baseSlot = static_cast<std::size_t>(blockSeed & 31ULL);
    std::array<std::size_t, 5U> planeSlots{};
    std::array<double, 5U> facetScales{};
    double polygonDistance = 0.0;
    for (std::size_t planeIndex = 0U; planeIndex < 5U; ++planeIndex) {
        const std::size_t jitter = static_cast<std::size_t>((blockSeed >> (5U + planeIndex)) & 1ULL);
        const std::size_t slot = (baseSlot + basePlaneOffsets[planeIndex] + jitter) & 31ULL;
        planeSlots[planeIndex] = slot;
        facetScales[planeIndex] = 0.88 + 0.08 * static_cast<double>((blockSeed >> (16U + 2U * planeIndex)) & 3ULL);
        const double projection =
            normalizedX * detail::unitCirclePhaseCosines[slot] + normalizedY * detail::unitCirclePhaseSines[slot];
        polygonDistance = std::max(polygonDistance, projection * facetScales[planeIndex]);
    }

    const std::size_t tiltSlot = static_cast<std::size_t>((blockSeed >> 28U) & 31ULL);
    const double tiltCosine = detail::unitCirclePhaseCosines[tiltSlot];
    const double tiltSine = detail::unitCirclePhaseSines[tiltSlot];

    const double circularDistance = std::sqrt(radiusSquared);
    const double blendedDistance = 0.82 * polygonDistance + 0.18 * circularDistance;
    const double inverseCoreRadiusFraction = 1.0 / coreRadiusFraction;
    const double normalizedCoreCoordinate = blendedDistance * inverseCoreRadiusFraction;

    double rockBody = 0.0;
    if (normalizedCoreCoordinate < 1.0) {
        const double squared = normalizedCoreCoordinate * normalizedCoreCoordinate;
        const double quartic = squared * squared;
        const double plateau = 1.0 - quartic;
        const double roofTilt = (normalizedX * tiltCosine + normalizedY * tiltSine) * inverseCoreRadiusFraction;
        rockBody = plateau * plateau * (1.0 + 0.24 * roofTilt);
        rockInteriorOut = std::clamp(1.30 * plateau, 0.0, 1.0);
    }

    // Pure-function thread-local memoization for the 32-ray per-seed collarRatio quadrature (adjacent chunk/tile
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
        // Exact per-seed 32-ray polar quadrature of rockBody: integral_0^R (1 - (r/R)^4)^2 * (1 + alpha*r/c) r dr =
        // R^2 * (4/15 + (32/231) * alpha * R/c), balanced against outer collar integral_0^1 (1 - s^2)^2 s ds = 1/6.
        // Because raySlot and planeSlot lie on the exact 32-step unit circle, cos(theta_ray - theta_plane) is an
        // exact table lookup at (raySlot - planeSlot) & 31.
        constexpr double radialUniformMoment = 4.0 / 15.0;
        constexpr double radialLinearMoment = 32.0 / 231.0;
        const double coreRadiusSquared = coreRadiusFraction * coreRadiusFraction;
        double rockIntegralSum = 0.0;
        for (std::size_t raySlot = 0U; raySlot < 32U; ++raySlot) {
            double rayPolygon = 0.0;
            for (std::size_t planeIndex = 0U; planeIndex < 5U; ++planeIndex) {
                const double projection = detail::unitCirclePhaseCosines[(raySlot - planeSlots[planeIndex]) & 31U];
                rayPolygon = std::max(rayPolygon, projection * facetScales[planeIndex]);
            }
            const double inverseRayDistance = 1.0 / (0.82 * rayPolygon + 0.18);
            const double tiltProjection = detail::unitCirclePhaseCosines[(raySlot - tiltSlot) & 31U];
            rockIntegralSum +=
                (inverseRayDistance * inverseRayDistance) *
                (radialUniformMoment + radialLinearMoment * (0.24 * tiltProjection * inverseRayDistance));
        }
        collarRatio = (6.0 / 32.0) * coreRadiusSquared * rockIntegralSum;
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
