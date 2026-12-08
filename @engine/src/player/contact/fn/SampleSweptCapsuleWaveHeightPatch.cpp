#include "player/contact/fn/SampleSweptCapsuleWaveHeightPatch.hpp"

#include "player/contact/constant/LiquidContactThresholds.hpp"
#include "player/contact/fn/ComputeFineCollisionPatchCenter.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::player {

namespace {

// Single-pass exact swept-capsule free-surface height query over a horizontal segment A -> B (#127 P2).
// Distinguishes liquid wave crests (surfaceHeight > solidHeight + 0.05 m) from solid cliffs so narrow
// liquid crests (< 1 frame step wide, down to a single 0.125 m D0 voxel) lift Fly/Walk cleanly while
// solid cliffs remain governed strictly by horizontal capsule wall-blocking.
CapsuleHeightSample sampleSingleSweptWavePatchGrid(
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& surfaceGrid,
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& solidGrid,
    float spacingMeters,
    float patchCenterEastMeters,
    float patchCenterNorthMeters,
    float startEastMeters,
    float startNorthMeters,
    float endEastMeters,
    float endNorthMeters,
    float capsuleRadiusMeters,
    float solidClimbableHeightMeters
) noexcept {
    CapsuleHeightSample sample{};
    constexpr int kPatchDimension = static_cast<int>(gpu::kGpuSurfaceProbePatchDimension);
    const float halfSpan = 0.5f * static_cast<float>(kPatchDimension) * spacingMeters;

    const float startRelativeEast = startEastMeters - patchCenterEastMeters;
    const float startRelativeNorth = startNorthMeters - patchCenterNorthMeters;
    const float endRelativeEast = endEastMeters - patchCenterEastMeters;
    const float endRelativeNorth = endNorthMeters - patchCenterNorthMeters;

    const float minimumSegmentEast = std::min(startRelativeEast, endRelativeEast);
    const float maximumSegmentEast = std::max(startRelativeEast, endRelativeEast);
    const float minimumSegmentNorth = std::min(startRelativeNorth, endRelativeNorth);
    const float maximumSegmentNorth = std::max(startRelativeNorth, endRelativeNorth);

    if (maximumSegmentEast + capsuleRadiusMeters < -halfSpan ||
        minimumSegmentEast - capsuleRadiusMeters > halfSpan ||
        maximumSegmentNorth + capsuleRadiusMeters < -halfSpan ||
        minimumSegmentNorth - capsuleRadiusMeters > halfSpan) {
        return sample;
    }

    sample.isFullyCovered =
        (minimumSegmentEast - capsuleRadiusMeters >= -halfSpan) &&
        (maximumSegmentEast + capsuleRadiusMeters <= halfSpan) &&
        (minimumSegmentNorth - capsuleRadiusMeters >= -halfSpan) &&
        (maximumSegmentNorth + capsuleRadiusMeters <= halfSpan);

    const int eastBegin = std::clamp(
        static_cast<int>(std::floor((minimumSegmentEast - capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );
    const int eastEnd = std::clamp(
        static_cast<int>(std::floor((maximumSegmentEast + capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );
    const int northBegin = std::clamp(
        static_cast<int>(std::floor((minimumSegmentNorth - capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );
    const int northEnd = std::clamp(
        static_cast<int>(std::floor((maximumSegmentNorth + capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );

    const float segmentDeltaEast = endRelativeEast - startRelativeEast;
    const float segmentDeltaNorth = endRelativeNorth - startRelativeNorth;
    const float segmentLengthSquared =
        segmentDeltaEast * segmentDeltaEast + segmentDeltaNorth * segmentDeltaNorth;
    const float reciprocalSegmentLengthSquared =
        (segmentLengthSquared > 1.0e-10f) ? (1.0f / segmentLengthSquared) : 0.0f;
    const float radiusSquared = capsuleRadiusMeters * capsuleRadiusMeters;

    for (int northCell = northBegin; northCell <= northEnd; ++northCell) {
        const float cellMinimumNorth = static_cast<float>(northCell) * spacingMeters - halfSpan;
        const float cellMaximumNorth = cellMinimumNorth + spacingMeters;
        const float cellCenterNorth = cellMinimumNorth + 0.5f * spacingMeters;
        const std::size_t rowBase = static_cast<std::size_t>(northCell) * static_cast<std::size_t>(kPatchDimension);
        for (int eastCell = eastBegin; eastCell <= eastEnd; ++eastCell) {
            const float cellMinimumEast = static_cast<float>(eastCell) * spacingMeters - halfSpan;
            const float cellMaximumEast = cellMinimumEast + spacingMeters;
            const float cellCenterEast = cellMinimumEast + 0.5f * spacingMeters;

            const float projectionFraction = (segmentLengthSquared > 1.0e-10f)
                ? std::clamp(
                      ((cellCenterEast - startRelativeEast) * segmentDeltaEast +
                       (cellCenterNorth - startRelativeNorth) * segmentDeltaNorth) *
                          reciprocalSegmentLengthSquared,
                      0.0f,
                      1.0f
                  )
                : 0.0f;
            const float closestEast = startRelativeEast + segmentDeltaEast * projectionFraction;
            const float closestNorth = startRelativeNorth + segmentDeltaNorth * projectionFraction;
            const float deltaEast = std::max({cellMinimumEast - closestEast, closestEast - cellMaximumEast, 0.0f});
            const float deltaNorth = std::max({cellMinimumNorth - closestNorth, closestNorth - cellMaximumNorth, 0.0f});
            if ((deltaEast * deltaEast + deltaNorth * deltaNorth) >= radiusSquared) {
                continue;
            }

            const std::size_t cellIndex = rowBase + static_cast<std::size_t>(eastCell);
            const float cellSurfaceHeight = surfaceGrid[cellIndex];
            if (!std::isfinite(cellSurfaceHeight)) {
                continue;
            }
            const float cellSolidHeight = solidGrid[cellIndex];
            const bool isLiquidWaveCell =
                std::isfinite(cellSolidHeight) &&
                (cellSurfaceHeight > cellSolidHeight + kLiquidSurfaceSeparationThresholdMeters);
            if (isLiquidWaveCell || cellSurfaceHeight <= solidClimbableHeightMeters) {
                sample.hasSample = true;
                sample.maxHeightMeters = std::max(sample.maxHeightMeters, cellSurfaceHeight);
            }
        }
    }
    return sample;
}

} // namespace

CapsuleHeightSample sampleSweptCapsuleWaveHeightPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEastMeters,
    float startNorthMeters,
    float endEastMeters,
    float endNorthMeters,
    float capsuleRadiusMeters,
    float solidClimbableHeightMeters
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        return CapsuleHeightSample{};
    }
    const glm::vec2 finePatchCenterMeters = computeFineCollisionPatchCenterMeters(probe);
    const CapsuleHeightSample fine = sampleSingleSweptWavePatchGrid(
        probe.localSurfaceHeightPatch,
        probe.localSolidHeightPatch,
        gpu::kGpuSurfaceProbePatchSpacingMeters,
        finePatchCenterMeters.x,
        finePatchCenterMeters.y,
        startEastMeters,
        startNorthMeters,
        endEastMeters,
        endNorthMeters,
        capsuleRadiusMeters,
        solidClimbableHeightMeters
    );
    if (fine.isFullyCovered) {
        return fine;
    }
    CapsuleHeightSample coarse = sampleSingleSweptWavePatchGrid(
        probe.coarseSurfaceHeightPatch,
        probe.coarseSolidHeightPatch,
        gpu::kGpuSurfaceProbeCoarsePatchSpacingMeters,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        startEastMeters,
        startNorthMeters,
        endEastMeters,
        endNorthMeters,
        capsuleRadiusMeters,
        solidClimbableHeightMeters
    );
    if (fine.hasSample) {
        coarse.hasSample = true;
        coarse.maxHeightMeters = std::max(coarse.maxHeightMeters, fine.maxHeightMeters);
    }
    return coarse;
}

} // namespace derivean::engine::player
