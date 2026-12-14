#pragma once
#include "camera/schema/FlightView.hpp"
#include "terrain-detail/schema/Coverage.hpp"
#include "terrain-stream/schema/SurfaceSet.hpp"
#include "voxel-stream/schema/Frame.hpp"

namespace derivean::engine::terrainStream {
struct TerrainFrame {
    std::shared_ptr<const planetRun::Snapshot> snapshot;
    camera::FlightView view;
    std::shared_ptr<const terrainDetail::Coverage> coverage;
    std::vector<std::size_t> visibleRegions;
    std::vector<voxelStream::RegionCoordinate> nativeRegions;
    // Without a completed native window the entire visible exterior still comes from coverage.
    std::shared_ptr<const voxelStream::Frame> nativeFrame;
    std::shared_ptr<const SurfaceSet> surface;
    double coverageMilliseconds = 0;
    double preparationMilliseconds = 0;
};
} // namespace derivean::engine::terrainStream
