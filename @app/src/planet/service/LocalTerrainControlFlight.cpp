#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {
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
    if (!flight_ || flight_->eyeMeters != view->eyeMeters) {
        // Keep a full 2 m neighbourhood of the eye. One extra metre on each side lets the eye move
        // inside a retained window without rebuilding the native mesh or its collision shape.
        const auto aroundEye = [&](double distanceMeters) {
            const world::Vector3Double radius{distanceMeters, distanceMeters, distanceMeters};
            return engine::voxelStream::regionsCovering(
                {world::subtractVectors(view->eyeMeters, radius), world::addVectors(view->eyeMeters, radius)},
                view->eyeMeters);
        };
        auto required = aroundEye(2);
        auto window = aroundEye(3);
        if (!required || !window) {
            return std::unexpected(required ? window.error() : required.error());
        }
        visibleRegions_ = std::move(*required);
        flightWindow_ = std::move(*window);
    }
    flight_ = *view;
    return {};
}
} // namespace derivean::application
