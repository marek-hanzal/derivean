#include "planet/service/LocalTerrainControl.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <utility>

namespace derivean::application {
const std::optional<engine::voxelView::View>& LocalTerrainControl::camera() const {
    return camera_;
}

LocalTerrainControl::Frame LocalTerrainControl::frame() const {
    return frame_;
}

LocalTerrainControl::Result LocalTerrainControl::enter(const engine::voxelView::View& camera, SDL_Rect viewport,
                                                       bool daylight) {
    auto changed = changeCamera(camera, viewport);
    if (!changed) {
        return changed;
    }
    if (stream_) {
        stream_->deactivate();
    } else {
        try {
            stream_.emplace();
        } catch (const std::exception& failure) {
            camera_.reset();
            projection_.reset();
            visibleRegions_.clear();
            return std::unexpected(failure.what());
        }
    }
    ++selectionIdentity_;
    clearRequest();
    daylight_ = daylight;
    return {};
}

LocalTerrainControl::Result LocalTerrainControl::changeCamera(const engine::voxelView::View& camera,
                                                              SDL_Rect viewport) {
    if (viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("The local terrain viewport must have positive dimensions.");
    }
    auto projection = engine::voxelView::project(camera, static_cast<std::uint32_t>(viewport.w),
                                                 static_cast<std::uint32_t>(viewport.h));
    if (!projection) {
        return std::unexpected(projection.error());
    }
    auto regions =
        engine::voxelStream::regionsCovering(engine::voxelView::visibleBounds(*projection),
                                             world::addVectors(camera.surfaceMeters, camera.focusOffsetMeters));
    if (!regions) {
        return std::unexpected(regions.error());
    }
    projection_ = std::make_shared<const engine::voxelView::Projection>(*projection);
    visibleRegions_ = std::move(*regions);
    camera_ = camera;
    return {};
}

void LocalTerrainControl::setDaylight(bool daylight) {
    daylight_ = daylight;
}

} // namespace derivean::application
