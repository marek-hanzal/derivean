#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/service/RegionStream.hpp"

namespace derivean::engine::voxelStream {
namespace {
std::expected<RegionStream::GeometryView, std::string> buildGeometry(const Source& source, voxelGrid::VoxelBox box,
                                                                     std::stop_token stop) {
    if (stop.stop_requested()) {
        return std::unexpected("Local terrain geometry request superseded");
    }
    return voxelGrid::buildGeometry(source.matter, box);
}
} // namespace

RegionStream::RegionStream() : RegionStream(std::shared_ptr<const jolt::JoltLibrary>{}) {
}

RegionStream::RegionStream(std::shared_ptr<const jolt::JoltLibrary> library)
    : RegionStream(buildGeometry,
                   [library = std::move(library)](
                       const Source&, std::span<const GeometryView> regions, voxelGrid::VoxelIndex origin,
                       std::stop_token stop) mutable -> std::expected<CollisionView, std::string> {
                       if (stop.stop_requested()) {
                           return std::unexpected("Local terrain collision request superseded");
                       }
                       if (!library) {
                           library = voxelCollision::acquireJoltLibrary();
                       }
                       return voxelCollision::CollisionSnapshot::build(library, regions, origin);
                   }) {
}
} // namespace derivean::engine::voxelStream
