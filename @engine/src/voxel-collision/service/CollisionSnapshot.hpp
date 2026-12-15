#pragma once
#include "voxel-collision/schema/CollisionReading.hpp"
#include "voxel-collision/schema/CollisionSurface.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"

#include <expected>
#include <functional>
#include <memory>
#include <span>
#include <string>

namespace derivean::engine::jolt {
class JoltLibrary;
}

namespace derivean::engine::voxelCollision {

class CollisionSnapshot {
  public:
    // Every region must come from the same immutable MatterView. Support is explicit and optional.
    [[nodiscard]] static std::expected<std::shared_ptr<const CollisionSnapshot>, std::string> build(
        std::shared_ptr<const jolt::JoltLibrary> library, std::span<const voxelGrid::GeometryView> regions,
        voxelGrid::VoxelIndex origin, std::span<const voxelGrid::VoxelIndex> verifiedSupport = {});

    ~CollisionSnapshot();

    // A synchronous, order-independent predicate on exact native faces. An empty filter accepts every contact.
    using RayContactFilter = std::function<bool(const CollisionContact&)>;

    // Finite segments in planet coordinates. A hit refers to published geometry.
    [[nodiscard]] CollisionReading castRay(world::Vector3Double startMeters, world::Vector3Double endMeters,
                                           CollisionSurface surface = CollisionSurface::matterBoundary,
                                           const RayContactFilter& accepts = {}) const;

    // Contact distance is the distance traveled by the center, including zero for an initial contact.
    [[nodiscard]] CollisionReading castSphere(world::Vector3Double startCenterMeters,
                                              world::Vector3Double endCenterMeters, double radiusMeters,
                                              CollisionSurface surface) const;
    [[nodiscard]] CollisionReading castSupportSphere(world::Vector3Double startCenterMeters,
                                                     world::Vector3Double endCenterMeters, double radiusMeters) const;

    // A hit alone cannot certify coverage of the approach.
    [[nodiscard]] bool coversSweep(world::Vector3Double startMeters, world::Vector3Double endMeters,
                                   double radiusMeters) const;

  private:
    struct State;
    explicit CollisionSnapshot(std::unique_ptr<State> state);

    std::unique_ptr<State> state_;
};

} // namespace derivean::engine::voxelCollision
