#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer::detail {
namespace {

[[nodiscard]] std::uint64_t advanceMagmaCrustSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] std::uint64_t hashMagmaCrustLattice3d(std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ,
                                                    std::uint64_t seed) noexcept {
    return advanceMagmaCrustSplitMix64(seed ^ (static_cast<std::uint64_t>(cellX) * 0x9E3779B97F4A7C15ULL) ^
                                       (static_cast<std::uint64_t>(cellY) * 0xBF58476D1CE4E5B9ULL) ^
                                       (static_cast<std::uint64_t>(cellZ) * 0x94D049BB133111EBULL));
}

[[nodiscard]] double magmaCrustHashToUnitDouble(std::uint64_t bits) noexcept {
    return static_cast<double>(bits >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] glm::vec3 magmaCrustHashToSignedTripleFloat(std::uint64_t bits) noexcept {
    constexpr float inverseChannel = 2.0f / 2097151.0f;
    return {static_cast<float>(bits & 0x1FFFFFULL) * inverseChannel - 1.0f,
            static_cast<float>((bits >> 21U) & 0x1FFFFFULL) * inverseChannel - 1.0f,
            static_cast<float>((bits >> 42U) & 0x1FFFFFULL) * inverseChannel - 1.0f};
}

[[nodiscard]] glm::dvec3 evaluateMagmaCrustVectorNoise3d(const glm::dvec3& point, std::uint64_t seed) noexcept {
    const glm::dvec3 floored = glm::floor(point);
    const glm::vec3 fraction = glm::vec3(point - floored);
    const glm::vec3 smooth = fraction * fraction * (3.0f - 2.0f * fraction);
    const auto baseX = static_cast<std::int64_t>(floored.x);
    const auto baseY = static_cast<std::int64_t>(floored.y);
    const auto baseZ = static_cast<std::int64_t>(floored.z);
    const auto sampleCorner = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return magmaCrustHashToSignedTripleFloat(
            hashMagmaCrustLattice3d(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed));
    };
    const glm::vec3 corner00 = glm::mix(sampleCorner(0, 0, 0), sampleCorner(1, 0, 0), smooth.x);
    const glm::vec3 corner10 = glm::mix(sampleCorner(0, 1, 0), sampleCorner(1, 1, 0), smooth.x);
    const glm::vec3 corner01 = glm::mix(sampleCorner(0, 0, 1), sampleCorner(1, 0, 1), smooth.x);
    const glm::vec3 corner11 = glm::mix(sampleCorner(0, 1, 1), sampleCorner(1, 1, 1), smooth.x);
    const glm::vec3 blended =
        glm::mix(glm::mix(corner00, corner10, smooth.y), glm::mix(corner01, corner11, smooth.y), smooth.z);
    return glm::dvec3(blended);
}

} // namespace

MagmaCrustVoronoiPlateHit evaluateVoronoiPlate3d(const glm::dvec3& worldMeters, double cellSizeMeters,
                                                 std::uint64_t seed) noexcept {
    // Three-octave jagged non-periodic 3D domain warp (|grad warp| < 0.64) producing crisp angular basalt fractures.
    const double inverseCellSize = 1.0 / cellSizeMeters;
    const glm::dvec3 scaledBase = worldMeters * inverseCellSize;
    const glm::dvec3 coarseNoise =
        evaluateMagmaCrustVectorNoise3d(scaledBase * (1.0 / 0.64), seed ^ 0x11A2B3C4D5E6F701ULL);
    const glm::dvec3 fineNoise =
        evaluateMagmaCrustVectorNoise3d(scaledBase * (1.0 / 0.23), seed ^ 0x44D5E6F708192A34ULL);
    const glm::dvec3 microNoise =
        evaluateMagmaCrustVectorNoise3d(scaledBase * (1.0 / 0.10), seed ^ 0x77E8F90A1B2C3D45ULL);
    const glm::dvec3 scaled = scaledBase + 0.16 * coarseNoise + 0.055 * fineNoise + 0.018 * microNoise;
    const glm::dvec3 cellOrigin = glm::floor(scaled);
    const auto baseX = static_cast<std::int64_t>(cellOrigin.x);
    const auto baseY = static_cast<std::int64_t>(cellOrigin.y);
    const auto baseZ = static_cast<std::int64_t>(cellOrigin.z);
    const glm::vec3 localPosition = glm::vec3(scaled - cellOrigin);

    float bestDistanceSquared = 1.0e18f;
    float secondDistanceSquared = 1.0e18f;
    glm::vec3 bestOffset{0.0f};
    glm::vec3 secondOffset{1.0f, 0.0f, 0.0f};
    std::uint64_t bestCellHash = 0U;

    const auto evaluateCell = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        const std::uint64_t hash0 = hashMagmaCrustLattice3d(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed);
        const glm::vec3 offset =
            glm::vec3{static_cast<float>(offsetX), static_cast<float>(offsetY), static_cast<float>(offsetZ)} +
            (0.5f + 0.40f * magmaCrustHashToSignedTripleFloat(hash0)) - localPosition;
        const float distanceSquared = glm::dot(offset, offset);
        if (distanceSquared < bestDistanceSquared) {
            secondDistanceSquared = bestDistanceSquared;
            secondOffset = bestOffset;
            bestDistanceSquared = distanceSquared;
            bestOffset = offset;
            bestCellHash = hash0;
        } else if (distanceSquared < secondDistanceSquared) {
            secondDistanceSquared = distanceSquared;
            secondOffset = offset;
        }
    };

    // Probe the owning cell and its two nearest face-adjacent neighbors first to tighten secondDistanceSquared, then
    // exact-prune the remaining 3x3x3 neighborhood using the guaranteed [0.10, 0.90] feature-point bounds.
    const std::int64_t nearX = localPosition.x < 0.5f ? -1 : 1;
    const std::int64_t nearY = localPosition.y < 0.5f ? -1 : 1;
    const std::int64_t nearZ = localPosition.z < 0.5f ? -1 : 1;
    evaluateCell(0, 0, 0);
    evaluateCell(nearX, 0, 0);
    evaluateCell(0, nearY, 0);
    evaluateCell(0, 0, nearZ);

    const std::array<float, 3U> axisMinimumSquaredX{(localPosition.x + 0.10f) * (localPosition.x + 0.10f), 0.0f,
                                                    (1.10f - localPosition.x) * (1.10f - localPosition.x)};
    const std::array<float, 3U> axisMinimumSquaredY{(localPosition.y + 0.10f) * (localPosition.y + 0.10f), 0.0f,
                                                    (1.10f - localPosition.y) * (1.10f - localPosition.y)};
    const std::array<float, 3U> axisMinimumSquaredZ{(localPosition.z + 0.10f) * (localPosition.z + 0.10f), 0.0f,
                                                    (1.10f - localPosition.z) * (1.10f - localPosition.z)};

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        const float minimumZSquared = axisMinimumSquaredZ[static_cast<std::size_t>(offsetZ + 1)];
        if (minimumZSquared >= secondDistanceSquared) {
            continue;
        }
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            const float minimumYZSquared = minimumZSquared + axisMinimumSquaredY[static_cast<std::size_t>(offsetY + 1)];
            if (minimumYZSquared >= secondDistanceSquared) {
                continue;
            }
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                if ((offsetX == 0 && offsetY == 0 && offsetZ == 0) ||
                    (offsetX == nearX && offsetY == 0 && offsetZ == 0) ||
                    (offsetX == 0 && offsetY == nearY && offsetZ == 0) ||
                    (offsetX == 0 && offsetY == 0 && offsetZ == nearZ)) {
                    continue;
                }
                if (minimumYZSquared + axisMinimumSquaredX[static_cast<std::size_t>(offsetX + 1)] >=
                    secondDistanceSquared) {
                    continue;
                }
                evaluateCell(offsetX, offsetY, offsetZ);
            }
        }
    }

    const glm::dvec3 bestOffsetDouble = glm::dvec3(bestOffset);
    const glm::dvec3 secondOffsetDouble = glm::dvec3(secondOffset);
    const glm::dvec3 separation = secondOffsetDouble - bestOffsetDouble;
    const double separationLength = glm::length(separation);
    const double normalizedEdge = separationLength > 1.0e-9 ? glm::dot(0.5 * (bestOffsetDouble + secondOffsetDouble),
                                                                       separation / separationLength)
                                                            : 0.0;
    const std::uint64_t phaseHash = advanceMagmaCrustSplitMix64(bestCellHash ^ 0xA24BAED4963EE407ULL);
    const std::uint64_t periodHash = advanceMagmaCrustSplitMix64(phaseHash);
    return {std::max(0.0, normalizedEdge) * cellSizeMeters,
            magmaCrustHashToUnitDouble(phaseHash),
            0.78 + 0.44 * magmaCrustHashToUnitDouble(periodHash),
            2.0 * magmaCrustHashToUnitDouble(advanceMagmaCrustSplitMix64(periodHash)) - 1.0,
            std::clamp(1.0 + 0.34 * fineNoise.x + 0.16 * microNoise.y, 0.55, 1.48),
            0.6 * fineNoise.z + 0.4 * microNoise.z};
}

MagmaCrustScaleEvaluation evaluateSingleCrustScale(const glm::dvec3& worldMeters,
                                                   const MagmaCrustScaleDescriptor& descriptor,
                                                   double superheatFraction, double elapsedSeconds,
                                                   double filterWidthMeters, std::uint64_t baseSeed) noexcept {
    const double detailVisibility = computeScaleDetailVisibility(descriptor, filterWidthMeters);
    const double canonicalElevationVisibility =
        computeScaleDetailVisibility(descriptor, canonicalMagmaElevationFilterWidthMeters);
    if (!(detailVisibility > 1.0e-4) && !(canonicalElevationVisibility > 1.0e-4)) {
        return {0.0, 0.0, 0.72 - 0.14 * superheatFraction, 0.0, 0.0};
    }
    const MagmaCrustVoronoiPlateHit hit = resolveMagmaCrustVoronoiPlateHit(worldMeters, descriptor, baseSeed);
    return evaluateSingleCrustScaleFromHit(hit, descriptor, detailVisibility, superheatFraction, elapsedSeconds,
                                           filterWidthMeters, false);
}

} // namespace derivean::engine::surfaceExplorer::detail
