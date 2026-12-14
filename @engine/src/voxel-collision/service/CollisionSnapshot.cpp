#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-collision/fn/BuildCollisionMeshes.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"
#include "voxel-collision/fn/CollisionCoverage.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/CollisionCollectorImpl.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/SphereShape.h>
#include <Jolt/Physics/Collision/ShapeCast.h>
#include <Jolt/Physics/Collision/TransformedShape.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <tuple>

namespace derivean::engine::voxelCollision {

struct CollisionSnapshot::State {
    std::shared_ptr<const jolt::JoltLibrary> library;
    voxelGrid::VoxelIndex origin;
    world::Vector3Double originMeters;
    std::vector<world::SpaceBox> boxes;
    CollisionMeshes meshes;
};

namespace {

[[nodiscard]] bool withinCoordinateLimit(world::Vector3Double point, double limit) {
    return std::abs(point.coordinateX) <= limit && std::abs(point.coordinateY) <= limit &&
           std::abs(point.coordinateZ) <= limit;
}

[[nodiscard]] bool boxesOverlap(const voxelGrid::VoxelBox& first, const voxelGrid::VoxelBox& second) {
    return first.lower.coordinateX < second.upper.coordinateX && second.lower.coordinateX < first.upper.coordinateX &&
           first.lower.coordinateY < second.upper.coordinateY && second.lower.coordinateY < first.upper.coordinateY &&
           first.lower.coordinateZ < second.upper.coordinateZ && second.lower.coordinateZ < first.upper.coordinateZ;
}

[[nodiscard]] JPH::RVec3 preciseVector(world::Vector3Double vector) {
    return {vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

[[nodiscard]] JPH::Vec3 floatVector(world::Vector3Double vector) {
    return {static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
            static_cast<float>(vector.coordinateZ)};
}

[[nodiscard]] JPH::TransformedShape transformedMesh(const JPH::Shape* shape) {
    return {JPH::RVec3(shape->GetCenterOfMass()), JPH::Quat::sIdentity(), shape, JPH::BodyID()};
}

[[nodiscard]] const CollisionFace& faceForHit(const JPH::TransformedShape& mesh, std::span<const CollisionFace> faces,
                                              const JPH::SubShapeID& triangle) {
    return faces[static_cast<const JPH::MeshShape*>(mesh.mShape.GetPtr())->GetTriangleUserData(triangle)];
}

[[nodiscard]] CollisionReading hitReading(const CollisionFace& face, world::Vector3Double position, double distance) {
    return {CollisionStatus::hit, CollisionContact{face.voxel, face.face, position, distance, face.hasVerifiedSupport}};
}

constexpr std::array Coordinates{&world::Vector3Double::coordinateX, &world::Vector3Double::coordinateY,
                                 &world::Vector3Double::coordinateZ};

[[nodiscard]] auto faceCoordinate(voxelGrid::VoxelFace face) {
    return Coordinates[std::countr_zero(static_cast<unsigned>(face)) / 2];
}

[[nodiscard]] double facePlane(voxelGrid::VoxelFace face, world::Vector3Double corner) {
    const bool positive = std::countr_zero(static_cast<unsigned>(face)) % 2 != 0;
    return corner.*faceCoordinate(face) + (positive ? voxelGrid::VoxelEdgeMeters : 0.0);
}

// Jolt identifies the native face. Use its uncompressed plane for the reported boundary.
class NearestBoundary final : public JPH::CastRayCollector {
  public:
    NearestBoundary(const JPH::TransformedShape& mesh, std::span<const CollisionFace> faces,
                    voxelGrid::VoxelIndex origin, world::Vector3Double start, world::Vector3Double direction)
        : mesh(mesh), faces(faces), origin(origin), start(start), direction(direction) {
    }

    void AddHit(const JPH::RayCastResult& result) override {
        const auto& candidate = faceForHit(mesh, faces, result.mSubShapeID2);
        const auto coordinate = faceCoordinate(candidate.face);
        if (direction.*coordinate == 0.0) {
            return;
        }
        const auto corner = localCornerMeters(candidate.voxel, origin);
        const double candidateFraction =
            (facePlane(candidate.face, corner) - start.*coordinate) / (direction.*coordinate);
        if (candidateFraction < 0.0 || candidateFraction > 1.0) {
            return;
        }
        if (!face || candidateFraction < fraction ||
            (candidateFraction == fraction &&
             std::tie(candidate.voxel, candidate.face) < std::tie(face->voxel, face->face))) {
            face = &candidate;
            fraction = candidateFraction;
        }
    }

    const JPH::TransformedShape& mesh;
    std::span<const CollisionFace> faces;
    voxelGrid::VoxelIndex origin;
    world::Vector3Double start;
    world::Vector3Double direction;
    const CollisionFace* face = nullptr;
    double fraction = 1.0;
};

} // namespace

CollisionSnapshot::CollisionSnapshot(std::unique_ptr<State> state) : state_(std::move(state)) {
}

CollisionSnapshot::~CollisionSnapshot() = default;

std::expected<std::shared_ptr<const CollisionSnapshot>, std::string> CollisionSnapshot::build(
    std::shared_ptr<const jolt::JoltLibrary> library, std::span<const voxelGrid::GeometryView> regions,
    voxelGrid::VoxelIndex origin, std::span<const voxelGrid::VoxelIndex> verifiedSupport) {
    if (!library || regions.empty() || std::ranges::any_of(regions, [](const auto& region) {
            return !region || !region->matter;
        })) {
        return std::unexpected("Native collision requires Jolt and at least one available region");
    }
    std::vector<voxelGrid::GeometryView> orderedRegions(regions.begin(), regions.end());
    std::ranges::sort(orderedRegions, {}, [](const auto& region) {
        return region->box.lower;
    });

    auto state = std::make_unique<State>();
    state->library = std::move(library);
    state->origin = origin;
    state->originMeters = voxelGrid::voxelCornerMeters(origin);
    state->boxes.reserve(regions.size());
    const auto& matter = orderedRegions.front()->matter;
    for (std::size_t regionIndex = 0; regionIndex < orderedRegions.size(); ++regionIndex) {
        const auto& region = orderedRegions[regionIndex];
        const auto& box = region->box;
        const auto lower = localCornerMeters(box.lower, origin);
        const auto upper = localCornerMeters(box.upper, origin);
        if (region->matter != matter || lower.coordinateX >= upper.coordinateX ||
            lower.coordinateY >= upper.coordinateY || lower.coordinateZ >= upper.coordinateZ ||
            !withinCoordinateLimit(lower, MaximumShapeCoordinateMeters) ||
            !withinCoordinateLimit(upper, MaximumShapeCoordinateMeters)) {
            return std::unexpected("Collision regions must share one matter snapshot and fit around the local origin");
        }
        for (std::size_t earlierIndex = 0; earlierIndex < regionIndex; ++earlierIndex) {
            if (boxesOverlap(box, orderedRegions[earlierIndex]->box)) {
                return std::unexpected("Native collision regions overlap");
            }
        }
        state->boxes.push_back({lower, upper});
    }

    auto meshes = buildCollisionMeshes(orderedRegions, origin, verifiedSupport);
    if (!meshes) {
        return std::unexpected(std::move(meshes.error()));
    }
    state->meshes = std::move(*meshes);
    return std::shared_ptr<const CollisionSnapshot>(new CollisionSnapshot(std::move(state)));
}

CollisionReading CollisionSnapshot::castRay(world::Vector3Double startMeters, world::Vector3Double endMeters,
                                            CollisionSurface surface) const {
    const auto start = world::subtractVectors(startMeters, state_->originMeters);
    const auto end = world::subtractVectors(endMeters, state_->originMeters);
    if (!withinCoordinateLimit(start, MaximumQueryCoordinateMeters) ||
        !withinCoordinateLimit(end, MaximumQueryCoordinateMeters) || start == end) {
        return {CollisionStatus::invalid, std::nullopt};
    }
    const auto direction = world::subtractVectors(end, start);
    const auto& shape = surface == CollisionSurface::verifiedSupport ? state_->meshes.support : state_->meshes.matter;
    if (shape) {
        const auto mesh = transformedMesh(shape.GetPtr());
        // The small extension avoids dropping a closed endpoint when the codec moves a mesh vertex.
        constexpr double RayDiscoveryExtensionMeters = 1.0 / 1024.0;
        const double length = std::hypot(direction.coordinateX, direction.coordinateY, direction.coordinateZ);
        const auto extension = world::scaleVector(
            {direction.coordinateX / length, direction.coordinateY / length, direction.coordinateZ / length},
            RayDiscoveryExtensionMeters);
        const JPH::RRayCast ray(preciseVector(world::subtractVectors(start, extension)),
                                floatVector(world::addVectors(direction, world::scaleVector(extension, 2.0))));
        JPH::RayCastSettings settings;
        settings.mBackFaceModeTriangles = JPH::EBackFaceMode::CollideWithBackFaces;
        NearestBoundary nearest(mesh, state_->meshes.faces, state_->origin, start, direction);
        mesh.CastRay(ray, settings, nearest);
        if (nearest.face) {
            auto position = world::addVectors(startMeters, world::scaleVector(direction, nearest.fraction));
            position.*faceCoordinate(nearest.face->face) =
                facePlane(nearest.face->face, voxelGrid::voxelCornerMeters(nearest.face->voxel));
            return hitReading(*nearest.face, position, length * nearest.fraction);
        }
    }

    return {coversRay(state_->boxes, start, direction) ? CollisionStatus::clear : CollisionStatus::unavailable,
            std::nullopt};
}

CollisionReading CollisionSnapshot::castSupportSphere(world::Vector3Double startCenterMeters,
                                                      world::Vector3Double endCenterMeters, double radiusMeters) const {
    const auto start = world::subtractVectors(startCenterMeters, state_->originMeters);
    const auto end = world::subtractVectors(endCenterMeters, state_->originMeters);
    const float radius = static_cast<float>(radiusMeters);
    if (!withinCoordinateLimit(start, MaximumQueryCoordinateMeters) ||
        !withinCoordinateLimit(end, MaximumQueryCoordinateMeters) || !(radius > 0) ||
        radiusMeters > MaximumShapeCoordinateMeters) {
        return {CollisionStatus::invalid, std::nullopt};
    }
    if (state_->meshes.support) {
        const auto direction = world::subtractVectors(end, start);
        const auto mesh = transformedMesh(state_->meshes.support.GetPtr());
        const JPH::SphereShape sphere(radius);
        const JPH::RShapeCast cast(&sphere, JPH::Vec3::sReplicate(1.0f),
                                   JPH::RMat44::sTranslation(preciseVector(start)), floatVector(direction));
        JPH::ShapeCastSettings settings;
        settings.mBackFaceModeTriangles = JPH::EBackFaceMode::CollideWithBackFaces;
        settings.mActiveEdgeMovementDirection = cast.mDirection;
        settings.mReturnDeepestPoint = true;
        JPH::ClosestHitCollisionCollector<JPH::CastShapeCollector> nearest;
        mesh.CastShape(cast, settings, JPH::RVec3::sZero(), nearest);
        if (nearest.HadHit()) {
            const auto& result = nearest.mHit;
            const auto& face = faceForHit(mesh, state_->meshes.faces, result.mSubShapeID2);
            const world::Vector3Double point{result.mContactPointOn2.GetX(), result.mContactPointOn2.GetY(),
                                             result.mContactPointOn2.GetZ()};
            return hitReading(face, world::addVectors(state_->originMeters, point),
                              world::computeVectorLength(direction) * result.mFraction);
        }
    }

    return {coversSupportSweep(state_->boxes, start, end, radiusMeters) ? CollisionStatus::clear
                                                                        : CollisionStatus::unavailable,
            std::nullopt};
}

} // namespace derivean::engine::voxelCollision
