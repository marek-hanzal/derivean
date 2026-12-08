#include "player/contact/fn/SampleCapsuleHeightPatch.hpp"

#include "player/contact/fn/ComputeFineCollisionPatchCenter.hpp"
#include "player/contact/fn/MergeCapsuleLiquidContact.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "player/contact/fn/HasPlayerSupportAtLandingHeight.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::player {

namespace {

// Exact circular capsule vs voxel-column AABB overlap test over a single 32x32 GPU height patch.
// Compile-time specialization eliminates sqrt and cliff penetration work on free-surface queries (#127 Pass 2).
template <bool ComputeCliffPenetration>
CapsuleHeightSample sampleSingleHeightPatchGrid(
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& grid,
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& solidOrLiquidGrid,
    bool gridContainsCoarseLiquidDepth,
    float spacingMeters,
    float patchCenterEastMeters,
    float patchCenterNorthMeters,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingHeightMeters,
    float feetElevationMeters
) noexcept {
    CapsuleHeightSample sample{};
    constexpr int kDim = static_cast<int>(gpu::kGpuSurfaceProbePatchDimension);
    const float halfSpan = 0.5f * static_cast<float>(kDim) * spacingMeters;

    const float relE = centerEastMeters - patchCenterEastMeters;
    const float relN = centerNorthMeters - patchCenterNorthMeters;
    if (std::abs(relE) > halfSpan + capsuleRadiusMeters ||
        std::abs(relN) > halfSpan + capsuleRadiusMeters) {
        return sample;
    }
    sample.isFullyCovered =
        (std::abs(relE) + capsuleRadiusMeters <= halfSpan) &&
        (std::abs(relN) + capsuleRadiusMeters <= halfSpan);

    const int peMin = std::clamp(static_cast<int>(std::floor((relE - capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int peMax = std::clamp(static_cast<int>(std::floor((relE + capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int pnMin = std::clamp(static_cast<int>(std::floor((relN - capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int pnMax = std::clamp(static_cast<int>(std::floor((relN + capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const float radiusSq = capsuleRadiusMeters * capsuleRadiusMeters;

    for (int pn = pnMin; pn <= pnMax; ++pn) {
        const float minN = static_cast<float>(pn) * spacingMeters - halfSpan;
        const float maxN = minN + spacingMeters;
        const float dN = std::max({minN - relN, relN - maxN, 0.0f});
        const float dNSq = dN * dN;
        if (dNSq >= radiusSq) {
            continue;
        }
        const std::size_t rowBase = static_cast<std::size_t>(pn) * static_cast<std::size_t>(kDim);
        for (int pe = peMin; pe <= peMax; ++pe) {
            const float minE = static_cast<float>(pe) * spacingMeters - halfSpan;
            const float maxE = minE + spacingMeters;
            const float dE = std::max({minE - relE, relE - maxE, 0.0f});
            const float distSq = dE * dE + dNSq;
            if (distSq < radiusSq) {
                const std::size_t cellIndex = rowBase + static_cast<std::size_t>(pe);
                const float cellH = grid[cellIndex];
                if (!std::isfinite(cellH)) {
                    continue;
                }
                sample.hasSample = true;
                sample.maxHeightMeters = std::max(sample.maxHeightMeters, cellH);
                if constexpr (ComputeCliffPenetration) {
                    if (cellH > blockingHeightMeters) {
                        const float pen = capsuleRadiusMeters - std::sqrt(distSq);
                        sample.maxCliffPenetrationMeters = std::max(sample.maxCliffPenetrationMeters, pen);
                    }
                } else {
                    const float reference = solidOrLiquidGrid[cellIndex];
                    if (std::isfinite(reference)) {
                        const float depthMeters = gridContainsCoarseLiquidDepth ? reference : cellH - reference;
                        includeLiquidColumn(sample, cellH, depthMeters, feetElevationMeters);
                    }
                }
            }
        }
    }
    return sample;
}

// Multi-scale GPU patch lookup: fine (+/-2.0 m, 0.125 m) when fully covered, else coarse (+/-16.0 m, 1.0 m max-pooled).
template <bool ComputeCliffPenetration>
CapsuleHeightSample sampleMultiScaleCapsulePatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingHeightMeters,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        return CapsuleHeightSample{};
    }
    const glm::vec2 finePatchCenterMeters = computeFineCollisionPatchCenterMeters(probe);
    const CapsuleHeightSample fine = sampleSingleHeightPatchGrid<ComputeCliffPenetration>(
        ComputeCliffPenetration ? probe.localSolidHeightPatch : probe.localSurfaceHeightPatch,
        probe.localSolidHeightPatch,
        false,
        gpu::kGpuSurfaceProbePatchSpacingMeters,
        finePatchCenterMeters.x,
        finePatchCenterMeters.y,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingHeightMeters,
        feetElevationMeters
    );
    if (fine.isFullyCovered) {
        return fine;
    }
    CapsuleHeightSample coarse = sampleSingleHeightPatchGrid<ComputeCliffPenetration>(
        ComputeCliffPenetration ? probe.coarseSolidHeightPatch : probe.coarseSurfaceHeightPatch,
        probe.coarseLiquidDepthPatch,
        true,
        gpu::kGpuSurfaceProbeCoarsePatchSpacingMeters,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingHeightMeters,
        feetElevationMeters
    );
    if (fine.hasSample) {
        coarse.hasSample = true;
        coarse.maxHeightMeters = std::max(coarse.maxHeightMeters, fine.maxHeightMeters);
        if constexpr (ComputeCliffPenetration) {
            coarse.maxCliffPenetrationMeters = std::max(coarse.maxCliffPenetrationMeters, fine.maxCliffPenetrationMeters);
        } else {
            mergeLiquidSamples(coarse, fine);
        }
    }
    return coarse;
}

} // namespace

CapsuleHeightSample sampleCapsuleSolidPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingHeightMeters
) noexcept {
    return sampleMultiScaleCapsulePatch<true>(
        probe,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingHeightMeters
    );
}

CapsuleHeightSample sampleCapsuleSurfacePatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float feetElevationMeters
) noexcept {
    return sampleMultiScaleCapsulePatch<false>(
        probe, centerEastMeters, centerNorthMeters, capsuleRadiusMeters, 1.0e9f, feetElevationMeters
    );
}

bool hasPlayerSupportAtLandingHeight(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    const float landingFeetHeightMeters = probe.playerFootSurfaceHeightMeters;
    const float centerSolidHeightMeters =
        probe.footCenterSurfaceHeightMeters - probe.footMobileFluidDepthMeters;
    if (std::abs(landingFeetHeightMeters - centerSolidHeightMeters) <= kLiquidSurfaceSeparationThresholdMeters) {
        return true;
    }

    const CapsuleHeightSample solidSupport = sampleCapsuleSolidPatch(
        probe,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        kPlayerCapsuleRadiusMeters,
        landingFeetHeightMeters + kLiquidSurfaceSeparationThresholdMeters
    );
    return solidSupport.hasSample && solidSupport.isFullyCovered &&
        std::abs(landingFeetHeightMeters - solidSupport.maxHeightMeters) <= kLiquidSurfaceSeparationThresholdMeters;
}

} // namespace derivean::engine::player
