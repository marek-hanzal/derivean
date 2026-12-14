#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::engine::voxelView {
Selection pick(const Ray& ray, const voxelCollision::CollisionSnapshot* collision) {
    if (!collision) {
        return {ray, {}};
    }
    const auto endMeters =
        world::addVectors(ray.originMeters, world::scaleVector(ray.direction, ray.maximumDistanceMeters));
    return {ray, collision->castRay(ray.originMeters, endMeters)};
}
} // namespace derivean::engine::voxelView
