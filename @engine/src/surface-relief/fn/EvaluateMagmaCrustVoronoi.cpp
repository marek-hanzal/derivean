#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"

#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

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
    const double fadeIn = descriptor.minimumVisibleFilterMeters > 0.0
                              ? magmaCrustSmoothRamp(filterWidthMeters, 0.5 * descriptor.minimumVisibleFilterMeters,
                                                     1.8 * descriptor.minimumVisibleFilterMeters)
                              : 1.0;
    const double fadeOut = 1.0 - magmaCrustSmoothRamp(filterWidthMeters, 0.15 * descriptor.cellSizeMeters,
                                                      0.45 * descriptor.cellSizeMeters);
    const double detailVisibility = fadeIn * fadeOut;
    const double meanAgeUnit = 0.72 - 0.14 * superheatFraction;
    if (!(detailVisibility > 1.0e-4)) {
        return {0.0, 0.0, meanAgeUnit, 0.0, 0.0};
    }

    const MagmaCrustVoronoiPlateHit hit =
        evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, baseSeed ^ descriptor.seedSalt);
    const double riftHalfWidth =
        descriptor.baseRiftHalfWidthMeters * (0.86 + 0.44 * superheatFraction) * hit.widthModulation;
    const auto computeResolvedRift = [&](double sampleFilterWidthMeters) noexcept -> double {
        const double transitionMeters = std::max(0.24 * riftHalfWidth, 0.72 * sampleFilterWidthMeters);
        const double rawRift =
            1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, std::max(0.0, riftHalfWidth - 0.25 * transitionMeters),
                                       riftHalfWidth + transitionMeters);
        const double widthConservation =
            std::min(1.0, (2.4 * riftHalfWidth) / std::max(2.4 * riftHalfWidth, sampleFilterWidthMeters));
        const double clampedRawRift = std::clamp(rawRift, 0.0, 1.0);
        const double shapedRift =
            (clampedRawRift > 0.0 && clampedRawRift < 1.0) ? std::pow(clampedRawRift, 0.80) : clampedRawRift;
        return shapedRift * (0.68 + 0.32 * widthConservation);
    };
    const double resolvedRift = computeResolvedRift(filterWidthMeters);
    // Use a unified elevation filter width across the 0.25 m voxel <-> 0.50 m continuous-heightfield 60 m seam so
    // both sides of the seam evaluate bit-consistent basalt raft relief with zero step discontinuity.
    const double elevationFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.50 : filterWidthMeters;
    const double elevationResolvedRift = elevationFilterWidthMeters == filterWidthMeters
                                             ? resolvedRift
                                             : computeResolvedRift(elevationFilterWidthMeters);

    const double effectivePeriod =
        std::max(20.0, descriptor.cyclePeriodSeconds * hit.platePeriodJitter * (1.20 - 0.40 * superheatFraction));
    const double cycle = std::fmod(hit.platePhaseUnit + std::max(0.0, elapsedSeconds) / effectivePeriod, 1.0);
    const double founderingEnd = 0.07 + 0.06 * superheatFraction;
    const double founderingPulse = magmaCrustSmoothRamp(cycle, 0.0, 0.025) *
                                   (1.0 - magmaCrustSmoothRamp(cycle, founderingEnd - 0.02, founderingEnd + 0.04));
    const double marginBias =
        0.35 + 0.65 * (1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, 0.05 * descriptor.cellSizeMeters,
                                                  0.28 * descriptor.cellSizeMeters));
    const double resolvedFoundering = std::clamp(
        std::max(founderingPulse * marginBias, magmaCrustSmoothRamp(cycle, 0.93, 1.0) * 0.30 * marginBias), 0.0, 1.0);
    const double coolingProgress = std::clamp((cycle - founderingEnd) / std::max(0.1, 0.93 - founderingEnd), 0.0, 1.0);
    const double shapedCooling =
        (coolingProgress > 0.0 && coolingProgress < 1.0) ? std::pow(coolingProgress, 0.45) : coolingProgress;
    const double resolvedAge = std::clamp(shapedCooling * (1.0 - 0.85 * resolvedFoundering) +
                                              0.14 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness,
                                          0.0, 1.0);

    const double rimDistance = std::abs(hit.edgeDistanceMeters - (riftHalfWidth + 0.085 * descriptor.cellSizeMeters)) /
                               (0.075 * descriptor.cellSizeMeters);
    const double buckledRim =
        rimDistance < 1.0 ? ((1.0 - rimDistance * rimDistance) * (1.0 - rimDistance * rimDistance)) : 0.0;
    const double interiorWeight =
        magmaCrustSmoothRamp(hit.edgeDistanceMeters, riftHalfWidth, riftHalfWidth + 0.12 * descriptor.cellSizeMeters);
    const double raftRelief =
        (0.44 * interiorWeight + 0.48 * buckledRim + 0.18 * interiorWeight * hit.surfaceRoughness) *
        descriptor.reliefAmplitudeMeters * (0.45 + 0.55 * resolvedAge) * (1.0 - 0.80 * resolvedFoundering);
    const double reliefVisibility =
        detailVisibility * (1.0 - magmaCrustSmoothRamp(elevationFilterWidthMeters, 0.06 * descriptor.cellSizeMeters,
                                                       0.22 * descriptor.cellSizeMeters));
    return {detailVisibility * resolvedRift, detailVisibility * resolvedFoundering,
            meanAgeUnit + detailVisibility * (resolvedAge - meanAgeUnit),
            reliefVisibility * (raftRelief - 0.36 * descriptor.reliefAmplitudeMeters * elevationResolvedRift),
            detailVisibility};
}

} // namespace derivean::engine::surfaceExplorer::detail
