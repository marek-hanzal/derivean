#pragma once
#include "voxel-grid/schema/VoxelBox.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <expected>
#include <functional>
#include <span>
#include <stop_token>

namespace derivean::engine::jolt {
class JoltLibrary;
}

namespace derivean::engine::voxelStream {
// The stream owns one worker. Requests and reads run on the desktop/control thread.
class RegionStream final {
  public:
    using GeometryView = std::shared_ptr<const voxelGrid::Geometry>;
    using CollisionView = std::shared_ptr<const voxelCollision::CollisionSnapshot>;
    using FrameHandle = std::shared_ptr<const Frame>;
    using GeometryBuilder =
        std::function<std::expected<GeometryView, std::string>(const Source&, voxelGrid::VoxelBox, std::stop_token)>;
    using CollisionBuilder = std::function<std::expected<CollisionView, std::string>(
        const Source&, std::span<const GeometryView>, voxelGrid::VoxelIndex, std::stop_token)>;

    RegionStream();
    explicit RegionStream(std::shared_ptr<const jolt::JoltLibrary> library);
    RegionStream(GeometryBuilder geometryBuilder, CollisionBuilder collisionBuilder);
    ~RegionStream();

    // Both disjoint lists use highest priority first. Ahead jobs can only populate the cache after publication.
    [[nodiscard]] std::expected<void, std::string> request(Source source, std::uint64_t selection,
                                                           std::span<const RegionCoordinate> regions,
                                                           std::span<const RegionCoordinate> ahead = {});
    [[nodiscard]] FrameHandle read() const;

    // Drop queued and in-flight work, retaining completed products for a return to this snapshot.
    void deactivate();
    // In addition, release the snapshot and cache after replacing the run.
    void reset();

  private:
    struct State;
    std::unique_ptr<State> state;
};
} // namespace derivean::engine::voxelStream
