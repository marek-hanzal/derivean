#pragma once
#include "planet/schema/LocalTerrainFrame.hpp"
#include "voxel-view/schema/FlightTarget.hpp"
#include "voxel-view/schema/Ray.hpp"

namespace derivean::application {
// Only a pending request holds images. A completed request retains just its receipt.
struct SurfaceFlight {
    std::uint64_t requestNumber;
    std::uint64_t frameNumber;
    engine::voxelView::Ray ray;
    engine::voxelView::FlightTarget target;
    std::shared_ptr<const engine::planetRun::Snapshot> source;
    std::shared_ptr<const LocalTerrainFrame> departure;
    std::shared_ptr<const LocalTerrainFrame> arrival{};
    std::string error{};
};
} // namespace derivean::application
