#include "player/contact/fn/RefineCapsuleLiquidContact.hpp"

#include "player/contact/fn/MergeCapsuleLiquidContact.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::player {

void refineCapsuleLiquidContact(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    CapsuleHeightSample& surface,
    float feetElevationMeters
) noexcept {
    const auto* liquidPatch = probe.liquidContactPatch.get();
    if (liquidPatch == nullptr || liquidPatch->validFlag < 0.5f) {
        return;
    }

    constexpr int dimension = static_cast<int>(gpu::kGpuSurfaceProbeLiquidPatchDimension);
    constexpr float spacingMeters = gpu::kGpuSurfaceProbePatchSpacingMeters;
    constexpr float patchSpanMeters = static_cast<float>(dimension) * spacingMeters;
    const float relativeEastMeters = centerEastMeters - probe.patchCenterEastMeters - liquidPatch->minimumRelativeEastMeters;
    const float relativeNorthMeters = centerNorthMeters - probe.patchCenterNorthMeters - liquidPatch->minimumRelativeNorthMeters;
    if (relativeEastMeters < -capsuleRadiusMeters || relativeEastMeters > patchSpanMeters + capsuleRadiusMeters ||
        relativeNorthMeters < -capsuleRadiusMeters || relativeNorthMeters > patchSpanMeters + capsuleRadiusMeters) {
        return;
    }

    bool liquidPatchCoversCapsule = relativeEastMeters >= capsuleRadiusMeters &&
        relativeNorthMeters >= capsuleRadiusMeters && relativeEastMeters + capsuleRadiusMeters <= patchSpanMeters &&
        relativeNorthMeters + capsuleRadiusMeters <= patchSpanMeters;
    const auto columnAt = [](float coordinateMeters) {
        return std::clamp(static_cast<int>(std::floor(coordinateMeters / spacingMeters)), 0, dimension - 1);
    };
    const int firstEastColumn = columnAt(relativeEastMeters - capsuleRadiusMeters);
    const int lastEastColumn = columnAt(relativeEastMeters + capsuleRadiusMeters);
    const int firstNorthColumn = columnAt(relativeNorthMeters - capsuleRadiusMeters);
    const int lastNorthColumn = columnAt(relativeNorthMeters + capsuleRadiusMeters);
    const float radiusSquaredMeters = capsuleRadiusMeters * capsuleRadiusMeters;
    CapsuleHeightSample liquid{};
    for (int northColumn = firstNorthColumn; northColumn <= lastNorthColumn; ++northColumn) {
        const float minimumNorthMeters = static_cast<float>(northColumn) * spacingMeters;
        const float distanceNorthMeters = std::max({minimumNorthMeters - relativeNorthMeters,
            relativeNorthMeters - (minimumNorthMeters + spacingMeters), 0.0f});
        for (int eastColumn = firstEastColumn; eastColumn <= lastEastColumn; ++eastColumn) {
            const float minimumEastMeters = static_cast<float>(eastColumn) * spacingMeters;
            const float distanceEastMeters = std::max({minimumEastMeters - relativeEastMeters,
                relativeEastMeters - (minimumEastMeters + spacingMeters), 0.0f});
            if (distanceEastMeters * distanceEastMeters + distanceNorthMeters * distanceNorthMeters >= radiusSquaredMeters) {
                continue;
            }
            const auto& column = liquidPatch->columns[static_cast<std::size_t>(northColumn * dimension + eastColumn)];
            if (column.liquidDepthMeters < 0.0f || !std::isfinite(column.liquidDepthMeters) ||
                !std::isfinite(column.surfaceHeightMeters)) {
                liquidPatchCoversCapsule = false;
                continue;
            }
            includeLiquidColumn(liquid, column.surfaceHeightMeters, column.liquidDepthMeters, feetElevationMeters);
        }
    }
    if (liquidPatchCoversCapsule) {
        surface.liquidSurfaceHeightMeters = liquid.liquidSurfaceHeightMeters;
        surface.liquidDepthMeters = liquid.liquidDepthMeters;
        surface.contactedLiquidSurfaceHeightMeters = liquid.contactedLiquidSurfaceHeightMeters;
    } else {
        mergeLiquidSamples(surface, liquid);
    }
}

} // namespace derivean::engine::player
