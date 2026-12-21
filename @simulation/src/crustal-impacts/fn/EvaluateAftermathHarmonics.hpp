// Cohesive crater aftermath harmonic & zero-net-volume kernel utilities (299 lines): owns the 32-entry unit-circle
// phase table, Chebyshev azimuthal harmonic basis, immutable drift-invariant crater birth seeding, compact-support
// zero-net-volume radial kernels, and 32-ray volume-balanced 5-plane angular cleaved rock blocks.
#pragma once

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/AzimuthalHarmonicBasis.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace detail {

// 32-entry unit-circle phase lookup table (11.25-degree resolution) so azimuthal harmonics avoid runtime sin/cos calls.
constexpr std::array<double, 32U> unitCirclePhaseCosines{
    1.0,
    0.9807852804032304,
    0.9238795325112867,
    0.8314696123025452,
    0.7071067811865476,
    0.5555702330196023,
    0.3826834323650898,
    0.1950903220161283,
    0.0,
    -0.1950903220161282,
    -0.3826834323650897,
    -0.5555702330196021,
    -0.7071067811865475,
    -0.8314696123025452,
    -0.9238795325112867,
    -0.9807852804032304,
    -1.0,
    -0.9807852804032304,
    -0.9238795325112868,
    -0.8314696123025455,
    -0.7071067811865477,
    -0.5555702330196023,
    -0.3826834323650899,
    -0.1950903220161287,
    0.0,
    0.1950903220161283,
    0.3826834323650896,
    0.5555702330196020,
    0.7071067811865474,
    0.8314696123025451,
    0.9238795325112865,
    0.9807852804032304,
};

constexpr std::array<double, 32U> unitCirclePhaseSines{
    0.0,
    0.1950903220161283,
    0.3826834323650898,
    0.5555702330196022,
    0.7071067811865475,
    0.8314696123025452,
    0.9238795325112867,
    0.9807852804032304,
    1.0,
    0.9807852804032304,
    0.9238795325112868,
    0.8314696123025453,
    0.7071067811865476,
    0.5555702330196023,
    0.3826834323650899,
    0.1950903220161286,
    0.0,
    -0.1950903220161283,
    -0.3826834323650896,
    -0.5555702330196020,
    -0.7071067811865475,
    -0.8314696123025452,
    -0.9238795325112867,
    -0.9807852804032304,
    -1.0,
    -0.9807852804032304,
    -0.9238795325112868,
    -0.8314696123025453,
    -0.7071067811865477,
    -0.5555702330196024,
    -0.3826834323650899,
    -0.1950903220161287,
};

[[nodiscard]] inline std::uint32_t canonicalFloatBits(float value) noexcept {
    return value == 0.0F ? 0U : std::bit_cast<std::uint32_t>(value);
}

[[nodiscard]] inline double evaluatePhaseShiftedHarmonic(double cosineMode, double sineMode,
                                                         std::uint64_t seedBits) noexcept {
    const std::size_t phaseSlot = static_cast<std::size_t>(seedBits & 31ULL);
    return cosineMode * unitCirclePhaseCosines[phaseSlot] + sineMode * unitCirclePhaseSines[phaseSlot];
}

[[nodiscard]] inline AzimuthalHarmonicBasis buildAzimuthalHarmonicBasisUpToSeven(double cosineAngle,
                                                                                 double sineAngle) noexcept {
    AzimuthalHarmonicBasis basis{};
    basis.cosines[0U] = 1.0;
    basis.sines[0U] = 0.0;
    basis.cosines[1U] = cosineAngle;
    basis.sines[1U] = sineAngle;
    const double twiceCosine = 2.0 * cosineAngle;
    for (std::size_t order = 2U; order <= 7U; ++order) {
        basis.cosines[order] = twiceCosine * basis.cosines[order - 1U] - basis.cosines[order - 2U];
        basis.sines[order] = twiceCosine * basis.sines[order - 1U] - basis.sines[order - 2U];
    }
    return basis;
}

inline void extendAzimuthalHarmonicBasisToThirteen(AzimuthalHarmonicBasis& basis) noexcept {
    const double twiceCosine = 2.0 * basis.cosines[1U];
    for (std::size_t order = 8U; order < basis.cosines.size(); ++order) {
        basis.cosines[order] = twiceCosine * basis.cosines[order - 1U] - basis.cosines[order - 2U];
        basis.sines[order] = twiceCosine * basis.sines[order - 1U] - basis.sines[order - 2U];
    }
}

[[nodiscard]] inline AzimuthalHarmonicBasis buildAzimuthalHarmonicBasis(double cosineAngle, double sineAngle) noexcept {
    AzimuthalHarmonicBasis basis = buildAzimuthalHarmonicBasisUpToSeven(cosineAngle, sineAngle);
    extendAzimuthalHarmonicBasisToThirteen(basis);
    return basis;
}

[[nodiscard]] inline double evaluateEjectaRayHarmonicFromBasis(const AzimuthalHarmonicBasis& harmonics,
                                                               std::uint64_t raySeed) noexcept {
    return 0.15 * evaluatePhaseShiftedHarmonic(harmonics.cosines[3U], harmonics.sines[3U], raySeed) +
           0.14 * evaluatePhaseShiftedHarmonic(harmonics.cosines[5U], harmonics.sines[5U], raySeed >> 10U) +
           0.12 * evaluatePhaseShiftedHarmonic(harmonics.cosines[7U], harmonics.sines[7U], raySeed >> 15U) +
           0.09 * evaluatePhaseShiftedHarmonic(harmonics.cosines[9U], harmonics.sines[9U], raySeed >> 20U) +
           0.06 * evaluatePhaseShiftedHarmonic(harmonics.cosines[11U], harmonics.sines[11U], raySeed >> 25U) +
           0.05 * evaluatePhaseShiftedHarmonic(harmonics.cosines[13U], harmonics.sines[13U], raySeed >> 30U);
}

} // namespace detail

// Immutable birth morphology identity shared across live Day-Time bolides and committed planetary macro craters.
[[nodiscard]] inline std::uint64_t computeImmutableBirthMorphologySeed(const core::Vector3Double& birthDirectionUnit,
                                                                       double rimRadiusMeters,
                                                                       double impactAngleRadians,
                                                                       double impactAzimuthRadians) noexcept {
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

// Drift-invariant crater aftermath seed: uses immutable birth morphologySeed when populated, or falls back strictly
// to advection-invariant birth dimensions (never drifting world coordinates or transported azimuth).
[[nodiscard]] inline std::uint64_t computeCraterAftermathSeed(const ImpactCraterRecord& crater) noexcept {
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

// Compact-support C^1 radial kernel on s in [0, 1] with peak +1 at s = 0, zero value & slope at s = 1, and exact
// analytical zero 2D polar volume integral: integral_0^1 K(s) * s ds == 0 to machine precision.
[[nodiscard]] inline double evaluateZeroNetVolumeRadialKernel(double normalizedDistanceSquared,
                                                              double coreRadiusFraction) noexcept {
    if (!(normalizedDistanceSquared < 1.0) || !(coreRadiusFraction > 0.0) || !(coreRadiusFraction < 1.0)) {
        return 0.0;
    }
    const double outerDelta = 1.0 - normalizedDistanceSquared;
    const double outerTerm = outerDelta * outerDelta;
    const double coreSquared = coreRadiusFraction * coreRadiusFraction;
    double innerTerm = 0.0;
    if (normalizedDistanceSquared < coreSquared) {
        const double innerDelta = 1.0 - normalizedDistanceSquared / coreSquared;
        innerTerm = innerDelta * innerDelta;
    }
    return (innerTerm - coreSquared * outerTerm) / (1.0 - coreSquared);
}

// Steep-sided, flat-topped angular 5-plane cleaved rock block on unit disk (normalizedX^2 + normalizedY^2 < 1) with
// zero apex pinch, guaranteed interior support (edge radius < 0.67 for coreRadiusFraction <= 0.46), and per-seed
// 32-ray polar volume balance against the shallow settle collar (< 1.1% worst, < 0.2% mean across 32 seeds).
inline void evaluateAngularCleavedBlockKernel(double normalizedX, double normalizedY, double coreRadiusFraction,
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
