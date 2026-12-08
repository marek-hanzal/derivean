#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "surface/fn/ComputeGreatCircleDistance.hpp"
#include <algorithm>

namespace derivean::render::simulation {

void upsertVisitedRegionHistory(
    SurfaceRegionPersistenceState& persistence,
    const VisitedSurfaceRegionHistory& history,
    double planetRadiusMeters
) {
    for (VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                history.currentAnchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            existing = history;
            return;
        }
    }
    persistence.visitedRegionHistories.push_back(history);
}

const VisitedSurfaceRegionHistory* findVisitedRegionHistory(
    const SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& anchor,
    double planetRadiusMeters
) noexcept {
    for (const VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                anchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            return &existing;
        }
    }
    return nullptr;
}

} // namespace derivean::render::simulation
