#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "voxel-view/fn/FlightSafety.hpp"

namespace derivean::application {
engine::voxelCollision::CollisionStatus LocalTerrainControl::checkEye(const Snapshot& snapshot,
                                                                      const engine::camera::FlightState& flight) const {
    const auto eye = engine::voxelView::moveFlight(flight, *snapshot, {}, completeFlightSource_.get());
    return eye ? eye->status : engine::voxelCollision::CollisionStatus::invalid;
}

LocalTerrainControl::Result LocalTerrainControl::changeFlight(const Snapshot& snapshot, SDL_Rect viewport,
                                                              const engine::camera::FlightState& flight) {
    if (viewport.x < 0 || viewport.y < 0 || viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("Flight needs a valid drawable viewport.");
    }
    const auto view =
        engine::camera::projectFlight(flight, engine::planetRun::describeRevision(*snapshot),
                                      {static_cast<std::uint32_t>(viewport.x), static_cast<std::uint32_t>(viewport.y),
                                       static_cast<std::uint32_t>(viewport.w), static_cast<std::uint32_t>(viewport.h)});
    if (!view) {
        return std::unexpected(view.error());
    }
    if (!flightStream_) {
        try {
            flightStream_.emplace();
        } catch (const std::exception& failure) {
            return std::unexpected(failure.what());
        }
    }
    // Input owns the view. Terrain preparation can lag for any number of frames.
    flight_ = *view;
    requestedSnapshot_ = snapshot;
    if (auto result = flightStream_->request(snapshot, *view); !result) {
        return result;
    }
    finishAppearance();
    const auto status = flightStream_->read();
    prepareFlightAppearance(status.frame);
    flightPending_ = status.pending || completeFlightSource_ != status.frame;
    if (!status.error.empty()) {
        return std::unexpected(status.error);
    }
    return {};
}
} // namespace derivean::application
