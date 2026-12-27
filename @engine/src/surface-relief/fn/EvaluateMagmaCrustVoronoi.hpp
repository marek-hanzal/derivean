#pragma once

#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

using MagmaCrustScaleCascadeDescriptor = detail::MagmaCrustScaleDescriptor;
inline constexpr std::size_t magmaCrustScaleCascadeCount = detail::magmaCrustScaleCascade.size();

[[nodiscard]] inline const MagmaCrustScaleCascadeDescriptor& magmaCrustScaleCascadeDescriptorAt(
    std::size_t scaleIndex) noexcept {
    return detail::magmaCrustScaleCascade[scaleIndex];
}

// Precomputed static 3D warped Voronoi plate hits for dynamic magma chunks (fine 0.25 m voxels and 8..64 m
// heightfields). evaluateVoronoiPlate3d has zero dependence on elapsedSeconds, so caching active-scale hits in
// CachedDynamicChunkBase yields bit-identical magma-crust evolution without repeating 3D Voronoi searches per tick.
struct CachedMagmaCrustVoronoiHits {
    std::array<detail::MagmaCrustVoronoiPlateHit, detail::magmaCrustScaleCascade.size()> scaleHits{};
    glm::dvec3 worldMeters{0.0, 0.0, 0.0};
    std::uint64_t baseSeed = 0U;
    std::uint8_t validScaleMask = 0U;
};

namespace detail {

// Canonical resolution-independent elevation filter width matching EvaluateSolidifiedBasaltCrust.cpp so molten
// magma-crust elevationDeltaMeters agrees bit-for-bit across all heightfield LOD seams while optical rifts and
// temperatures stay band-limited by filterWidthMeters.
inline constexpr double canonicalMagmaElevationFilterWidthMeters = 0.25;

[[nodiscard]] inline double computeScaleDetailVisibility(const MagmaCrustScaleDescriptor& descriptor,
                                                         double filterWidthMeters) noexcept {
    const double fadeIn = descriptor.minimumVisibleFilterMeters > 0.0
                              ? magmaCrustSmoothRamp(filterWidthMeters, 0.5 * descriptor.minimumVisibleFilterMeters,
                                                     1.8 * descriptor.minimumVisibleFilterMeters)
                              : 1.0;
    const double fadeOut = 1.0 - magmaCrustSmoothRamp(filterWidthMeters, 0.15 * descriptor.cellSizeMeters,
                                                      0.45 * descriptor.cellSizeMeters);
    return fadeIn * fadeOut;
}

[[nodiscard]] inline double computeResolvedScaleRift(double edgeDistanceMeters, double riftHalfWidth,
                                                     double sampleFilterWidthMeters) noexcept {
    const double transitionMeters = std::max(0.24 * riftHalfWidth, 0.72 * sampleFilterWidthMeters);
    const double outerEdge = riftHalfWidth + transitionMeters;
    if (edgeDistanceMeters >= outerEdge) {
        return 0.0;
    }
    const double rawRift =
        1.0 -
        magmaCrustSmoothRamp(edgeDistanceMeters, std::max(0.0, riftHalfWidth - 0.25 * transitionMeters), outerEdge);
    const double widthConservation =
        std::min(1.0, (2.4 * riftHalfWidth) / std::max(2.4 * riftHalfWidth, sampleFilterWidthMeters));
    const double clampedRawRift = std::clamp(rawRift, 0.0, 1.0);
    const double shapedRift =
        (clampedRawRift > 0.0 && clampedRawRift < 1.0) ? std::pow(clampedRawRift, 0.80) : clampedRawRift;
    return shapedRift * (0.68 + 0.32 * widthConservation);
}

[[nodiscard]] inline MagmaCrustScaleEvaluation evaluateSingleCrustScaleFromHit(
    const MagmaCrustVoronoiPlateHit& hit, const MagmaCrustScaleDescriptor& descriptor, double detailVisibility,
    double superheatFraction, double elapsedSeconds, double filterWidthMeters, bool elevationOnly) noexcept {
    const double meanAgeUnit = 0.72 - 0.14 * superheatFraction;
    const double riftHalfWidth =
        descriptor.baseRiftHalfWidthMeters * (0.86 + 0.44 * superheatFraction) * hit.widthModulation;
    const double canonicalElevationVisibility =
        computeScaleDetailVisibility(descriptor, canonicalMagmaElevationFilterWidthMeters);
    const double resolvedRift = (!elevationOnly && detailVisibility > 1.0e-4)
                                    ? computeResolvedScaleRift(hit.edgeDistanceMeters, riftHalfWidth, filterWidthMeters)
                                    : 0.0;
    const double elevationResolvedRift =
        canonicalElevationVisibility > 1.0e-4
            ? computeResolvedScaleRift(hit.edgeDistanceMeters, riftHalfWidth, canonicalMagmaElevationFilterWidthMeters)
            : 0.0;

    // Temperature-independent convective turnover period prevents global phase-jump re-glowing when bulk temperature
    // changes; strictly C1-periodic margin-confined rollover eliminates cycle-wrap jumps on rigid plate interiors.
    const double effectivePeriod = std::max(45.0, descriptor.cyclePeriodSeconds * hit.platePeriodJitter * 1.45);
    const double cycleTotal = hit.platePhaseUnit + std::max(0.0, elapsedSeconds) / effectivePeriod;
    const double cycle = cycleTotal - std::floor(cycleTotal);
    constexpr double founderingEnd = 0.16;
    const double founderingPulse =
        magmaCrustSmoothRamp(cycle, 0.0, 0.12) * (1.0 - magmaCrustSmoothRamp(cycle, 0.14, 0.30));
    const double rawMargin = 1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, 0.0, 0.22 * descriptor.cellSizeMeters);
    const double marginBias = rawMargin * rawMargin;
    const double resolvedFoundering = std::clamp(founderingPulse * 0.48 * marginBias, 0.0, 1.0);
    const double coolingProgress = std::clamp((cycle - founderingEnd) / (0.84 - founderingEnd), 0.0, 1.0);
    // Regularized initial thermal skin onset (t_0 = 0.04) removes the infinite t^-0.55 derivative singularity at
    // cycle == founderingEnd while preserving sqrt(t) diffusive cooling (Hon et al. 1994).
    const double regularizedCooling = (std::pow(coolingProgress + 0.04, 0.45) - 0.23492379) / (1.01779164 - 0.23492379);
    const double rawShapedCooling = std::clamp(regularizedCooling, 0.0, 1.0) * magmaCrustSmoothRamp(cycle, 0.14, 0.24);
    const double periodicCooling = rawShapedCooling * (1.0 - magmaCrustSmoothRamp(cycle, 0.84, 1.0));
    const double steadyInteriorAge =
        std::clamp(0.76 + 0.12 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness, 0.0, 1.0);
    const double marginCycleAge = std::clamp(periodicCooling * (1.0 - 0.55 * resolvedFoundering) +
                                                 0.14 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness,
                                             0.0, 1.0);
    const double resolvedAge = steadyInteriorAge + marginBias * (marginCycleAge - steadyInteriorAge);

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
        canonicalElevationVisibility *
        (1.0 - magmaCrustSmoothRamp(canonicalMagmaElevationFilterWidthMeters, 0.06 * descriptor.cellSizeMeters,
                                    0.22 * descriptor.cellSizeMeters));
    return {detailVisibility * resolvedRift, detailVisibility * resolvedFoundering,
            meanAgeUnit + detailVisibility * (resolvedAge - meanAgeUnit),
            reliefVisibility * (raftRelief - 0.36 * descriptor.reliefAmplitudeMeters * elevationResolvedRift),
            detailVisibility};
}

[[nodiscard]] inline const CachedMagmaCrustVoronoiHits*& activeThreadMagmaCrustVoronoiHits() noexcept {
    thread_local const CachedMagmaCrustVoronoiHits* activeHits = nullptr;
    return activeHits;
}

[[nodiscard]] inline MagmaCrustVoronoiPlateHit resolveMagmaCrustVoronoiPlateHit(
    const glm::dvec3& worldMeters, const MagmaCrustScaleDescriptor& descriptor, std::uint64_t baseSeed) noexcept {
    const CachedMagmaCrustVoronoiHits* cachedHits = activeThreadMagmaCrustVoronoiHits();
    if (cachedHits != nullptr && cachedHits->validScaleMask != 0U && cachedHits->baseSeed == baseSeed) {
        const glm::dvec3 deltaMeters = worldMeters - cachedHits->worldMeters;
        if (glm::dot(deltaMeters, deltaMeters) <= 1.0e-12) {
            for (std::size_t scaleIndex = 0U; scaleIndex < magmaCrustScaleCascade.size(); ++scaleIndex) {
                if ((cachedHits->validScaleMask & static_cast<std::uint8_t>(1U << scaleIndex)) != 0U &&
                    descriptor.seedSalt == magmaCrustScaleCascade[scaleIndex].seedSalt) {
                    return cachedHits->scaleHits[scaleIndex];
                }
            }
        }
    }
    return evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, baseSeed ^ descriptor.seedSalt);
}

} // namespace detail

[[nodiscard]] inline CachedMagmaCrustVoronoiHits precomputeMagmaCrustVoronoiHits(glm::dvec3 surfaceDirectionUnit,
                                                                                 double planetRadiusMeters,
                                                                                 std::uint64_t worldCrustSeed,
                                                                                 double filterWidthMeters) noexcept {
    CachedMagmaCrustVoronoiHits cached{};
    const double directionLength = glm::length(surfaceDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.5)) {
        return cached;
    }
    const glm::dvec3 normalizedDirection = surfaceDirectionUnit / directionLength;
    const glm::dvec3 worldMeters = normalizedDirection * std::max(planetRadiusMeters, 10'000.0);
    const double clampedFilterWidth = std::max(0.25, filterWidthMeters);
    const std::uint64_t seed = worldCrustSeed != 0U ? worldCrustSeed : 0x4D41474D413031ULL;
    for (std::size_t scaleIndex = 0U; scaleIndex < detail::magmaCrustScaleCascade.size(); ++scaleIndex) {
        const auto& descriptor = detail::magmaCrustScaleCascade[scaleIndex];
        if (detail::computeScaleDetailVisibility(descriptor, clampedFilterWidth) > 1.0e-4 ||
            detail::computeScaleDetailVisibility(descriptor, detail::canonicalMagmaElevationFilterWidthMeters) >
                1.0e-4) {
            cached.scaleHits[scaleIndex] =
                detail::evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, seed ^ descriptor.seedSalt);
            cached.validScaleMask |= static_cast<std::uint8_t>(1U << scaleIndex);
        }
    }
    cached.worldMeters = worldMeters;
    cached.baseSeed = seed;
    return cached;
}

struct ScopedMagmaCrustVoronoiCache {
    const CachedMagmaCrustVoronoiHits* previous = nullptr;

    explicit ScopedMagmaCrustVoronoiCache(const CachedMagmaCrustVoronoiHits* cachedHits) noexcept
        : previous(detail::activeThreadMagmaCrustVoronoiHits()) {
        if (cachedHits != nullptr && cachedHits->validScaleMask != 0U) {
            detail::activeThreadMagmaCrustVoronoiHits() = cachedHits;
        }
    }

    ~ScopedMagmaCrustVoronoiCache() noexcept {
        detail::activeThreadMagmaCrustVoronoiHits() = previous;
    }

    ScopedMagmaCrustVoronoiCache(const ScopedMagmaCrustVoronoiCache&) = delete;
    ScopedMagmaCrustVoronoiCache& operator=(const ScopedMagmaCrustVoronoiCache&) = delete;
};

} // namespace derivean::engine::surfaceExplorer
