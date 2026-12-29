#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDirtyRegionMask.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] inline bool quantizedBucketDiffers(double beforeValue, double afterValue) noexcept {
    constexpr double opticalQuantizationLevels = 256.0;
    return std::llround(std::clamp(beforeValue, 0.0, 1.0) * opticalQuantizationLevels) !=
           std::llround(std::clamp(afterValue, 0.0, 1.0) * opticalQuantizationLevels);
}

[[nodiscard]] inline std::int64_t quantizeElevationBucket(double elevationMeters) noexcept {
    constexpr double elevationBucketsPerMeter = 2'000.0; // Drift-free 0.5 mm fixed-grid quantization.
    constexpr double maximumQuantizableElevationMeters = 1.0e12;
    const double clampedElevationMeters =
        std::isfinite(elevationMeters)
            ? std::clamp(elevationMeters, -maximumQuantizableElevationMeters, maximumQuantizableElevationMeters)
            : 0.0;
    return static_cast<std::int64_t>(std::llround(clampedElevationMeters * elevationBucketsPerMeter));
}

[[nodiscard]] inline bool spanHasVisualOrCollisionChange(
    const stratifiedContinuum::StratifiedColumnSpan& beforeSpan,
    const stratifiedContinuum::StratifiedColumnSpan& afterSpan) noexcept {
    if (beforeSpan.materialPropertyRowIndex != afterSpan.materialPropertyRowIndex ||
        beforeSpan.carrierFluidPropertyRowIndex != afterSpan.carrierFluidPropertyRowIndex ||
        quantizeElevationBucket(beforeSpan.bottomElevationMeters) !=
            quantizeElevationBucket(afterSpan.bottomElevationMeters) ||
        quantizeElevationBucket(beforeSpan.topElevationMeters) !=
            quantizeElevationBucket(afterSpan.topElevationMeters)) {
        return true;
    }
    for (std::size_t constituentIndex = 0U; constituentIndex < stratifiedContinuum::solidConstituentEndMemberCount;
         ++constituentIndex) {
        if (quantizedBucketDiffers(beforeSpan.constituentSolidMassFractions[constituentIndex],
                                   afterSpan.constituentSolidMassFractions[constituentIndex])) {
            return true;
        }
    }
    return quantizedBucketDiffers(static_cast<double>(beforeSpan.porosityFraction),
                                  static_cast<double>(afterSpan.porosityFraction)) ||
           quantizedBucketDiffers(static_cast<double>(beforeSpan.cementationFraction),
                                  static_cast<double>(afterSpan.cementationFraction)) ||
           quantizedBucketDiffers(static_cast<double>(beforeSpan.brittleDamageFraction),
                                  static_cast<double>(afterSpan.brittleDamageFraction)) ||
           quantizedBucketDiffers(static_cast<double>(beforeSpan.poreFluid.saturationFraction),
                                  static_cast<double>(afterSpan.poreFluid.saturationFraction)) ||
           quantizedBucketDiffers(static_cast<double>(beforeSpan.poreFluid.wetDarkeningReflectanceFactor),
                                  static_cast<double>(afterSpan.poreFluid.wetDarkeningReflectanceFactor));
}

// Extracts tight 3D dirty bounds for volumetric brick & Jolt collision invalidation using drift-free 0.5 mm elevation
// and 1/256 optical fixed-grid buckets so micro-steps never thrash while cumulative deflation invalidates reliably.
[[nodiscard]] inline stratifiedContinuum::StratifiedTileDirtyBounds buildVisualAndCollisionDirtyBounds(
    const stratifiedContinuum::StratifiedMatterVolume& volumeBefore,
    const stratifiedContinuum::StratifiedMatterVolume& volumeAfter,
    const StratifiedDirtyRegionMask& dirtyMask) noexcept {
    stratifiedContinuum::StratifiedTileDirtyBounds bounds{.hasVisualOrCollisionChange = false};
    if (!dirtyMask.hasAnyDirtyRegion || volumeBefore.columnCountEast != volumeAfter.columnCountEast ||
        volumeBefore.columnCountNorth != volumeAfter.columnCountNorth) {
        return bounds;
    }
    double minimumEast = std::numeric_limits<double>::infinity();
    double maximumEast = -std::numeric_limits<double>::infinity();
    double minimumNorth = std::numeric_limits<double>::infinity();
    double maximumNorth = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
    const double spacing = std::max(volumeAfter.columnSpacingMeters, minimumCoupledCellSpacingMeters);

    const std::size_t columnCount = dirtyMask.dirtyColumnFlags.size();
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (dirtyMask.dirtyColumnFlags[columnIndex] == 0U) {
            continue;
        }
        const std::size_t beforeBegin = volumeBefore.columnSpanOffsets[columnIndex];
        const std::size_t beforeEnd = volumeBefore.columnSpanOffsets[columnIndex + 1U];
        const std::size_t afterBegin = volumeAfter.columnSpanOffsets[columnIndex];
        const std::size_t afterEnd = volumeAfter.columnSpanOffsets[columnIndex + 1U];
        bool visualDirty = (beforeEnd - beforeBegin) != (afterEnd - afterBegin);
        if (!visualDirty) {
            for (std::size_t offset = 0U; offset < (afterEnd - afterBegin); ++offset) {
                if (spanHasVisualOrCollisionChange(volumeBefore.spans[beforeBegin + offset],
                                                   volumeAfter.spans[afterBegin + offset])) {
                    visualDirty = true;
                    break;
                }
            }
        }
        if (!visualDirty) {
            continue;
        }
        bounds.hasVisualOrCollisionChange = true;
        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volumeAfter.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / volumeAfter.columnCountEast);
        const double columnMinimumEast = volumeAfter.originEastMeters + static_cast<double>(eastIndex) * spacing;
        const double columnMinimumNorth = volumeAfter.originNorthMeters + static_cast<double>(northIndex) * spacing;
        minimumEast = std::min(minimumEast, columnMinimumEast);
        maximumEast = std::max(maximumEast, columnMinimumEast + spacing);
        minimumNorth = std::min(minimumNorth, columnMinimumNorth);
        maximumNorth = std::max(maximumNorth, columnMinimumNorth + spacing);
        minimumElevation = std::min(minimumElevation, dirtyMask.dirtyColumnMinimumElevationMeters[columnIndex]);
        maximumElevation = std::max(maximumElevation, dirtyMask.dirtyColumnMaximumElevationMeters[columnIndex]);
    }
    if (bounds.hasVisualOrCollisionChange) {
        bounds.minimumEastMeters = minimumEast;
        bounds.maximumEastMeters = maximumEast;
        bounds.minimumNorthMeters = minimumNorth;
        bounds.maximumNorthMeters = maximumNorth;
        bounds.minimumElevationMeters = minimumElevation;
        bounds.maximumElevationMeters = maximumElevation;
    }
    return bounds;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
