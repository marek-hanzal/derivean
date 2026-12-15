#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-collision/fn/BuildCollisionMeshes.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"
#include "voxel-collision/fn/CollisionCoverage.hpp"
#include "voxel-collision/fn/ReadRayContact.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <Jolt/Physics/Collision/CollideShape.h>
#include <Jolt/Physics/Collision/CollisionCollectorImpl.h>
#include <Jolt/Physics/Collision/Shape/BoxShape.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/SphereShape.h>
#include <Jolt/Physics/Collision/ShapeCast.h>
#include <Jolt/Physics/Collision/TransformedShape.h>

#include <algorithm>
#include <cmath>
#include <tuple>

namespace derivean::engine::voxelCollision {

struct CollisionSnapshot::State {
    std::shared_ptr<const jolt::JoltLibrary> library;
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

// Gather the compressed triangles near the segment before testing the uncompressed native faces.
class NearestBoundary final : public JPH::CollideShapeCollector {
  public:
    NearestBoundary(const JPH::TransformedShape& mesh, std::span<const CollisionFace> faces, world::Vector3Double start,
                    world::Vector3Double direction, double length, const CollisionSnapshot::RayContactFilter& accepts)
        : mesh(mesh), faces(faces), start(start), direction(direction), length(length), accepts(accepts) {
    }

    void AddHit(const JPH::CollideShapeResult& result) override {
        const auto candidate = readRayContact(faceForHit(mesh, faces, result.mSubShapeID2), start, direction, length);
        if (candidate &&
            (!contact || std::tie(candidate->distanceMeters, candidate->voxel, candidate->face) <
                             std::tie(contact->distanceMeters, contact->voxel, contact->face)) &&
            (!accepts || accepts(*candidate))) {
            contact = candidate;
        }
    }

    const JPH::TransformedShape& mesh;
    std::span<const CollisionFace> faces;
    world::Vector3Double start;
    world::Vector3Double direction;
    double length;
    const CollisionSnapshot::RayContactFilter& accepts;
    std::optional<CollisionContact> contact;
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
                                            CollisionSurface surface, const RayContactFilter& accepts) const {
    const auto start = world::subtractVectors(startMeters, state_->originMeters);
    const auto end = world::subtractVectors(endMeters, state_->originMeters);
    if (!withinCoordinateLimit(start, MaximumQueryCoordinateMeters) ||
        !withinCoordinateLimit(end, MaximumQueryCoordinateMeters) || startMeters == endMeters) {
        return {CollisionStatus::invalid, std::nullopt};
    }
    const auto direction = world::subtractVectors(endMeters, startMeters);
    const auto& shape = surface == CollisionSurface::verifiedSupport ? state_->meshes.support : state_->meshes.matter;
    if (shape) {
        const auto mesh = transformedMesh(shape.GetPtr());
        const double length = std::hypot(direction.coordinateX, direction.coordinateY, direction.coordinateZ);
        const auto unitDirection = world::Vector3Double{direction.coordinateX / length, direction.coordinateY / length,
                                                        direction.coordinateZ / length};
        // Compensate for Jolt's vertex encoding and float transforms in all directions, including at the endpoints.
        constexpr float RayDiscoveryMarginMeters = 1.0f / 1024.0f;
        const JPH::BoxShape probe(JPH::Vec3(RayDiscoveryMarginMeters, RayDiscoveryMarginMeters,
                                            static_cast<float>(length / 2) + RayDiscoveryMarginMeters),
                                  0.0f);
        const auto probeAxis = floatVector(unitDirection).Normalized();
        // The centered box has no front, so align it without a nearly antiparallel rotation.
        const auto rotation = JPH::Quat::sFromTo(JPH::Vec3::sAxisZ(), probeAxis.GetZ() < 0.0f ? -probeAxis : probeAxis);
        const auto center = world::addVectors(start, world::scaleVector(direction, 0.5));
        const auto transform = JPH::RMat44::sRotationTranslation(rotation, preciseVector(center));
        JPH::CollideShapeSettings settings;
        settings.mBackFaceMode = JPH::EBackFaceMode::CollideWithBackFaces;
        settings.mActiveEdgeMode = JPH::EActiveEdgeMode::CollideWithAll;
        NearestBoundary nearest(mesh, state_->meshes.faces, startMeters, direction, length, accepts);
        mesh.CollideShape(&probe, JPH::Vec3::sReplicate(1.0f), transform, settings, JPH::RVec3::sZero(), nearest);
        if (nearest.contact) {
            return {CollisionStatus::hit, nearest.contact};
        }
    }

    return {coversRay(state_->boxes, start, direction) ? CollisionStatus::clear : CollisionStatus::unavailable,
            std::nullopt};
}

CollisionReading CollisionSnapshot::castSupportSphere(world::Vector3Double startCenterMeters,
                                                      world::Vector3Double endCenterMeters, double radiusMeters) const {
    return castSphere(startCenterMeters, endCenterMeters, radiusMeters, CollisionSurface::verifiedSupport);
}

bool CollisionSnapshot::coversSweep(world::Vector3Double startMeters, world::Vector3Double endMeters,
                                    double radiusMeters) const {
    const auto start = world::subtractVectors(startMeters, state_->originMeters);
    const auto end = world::subtractVectors(endMeters, state_->originMeters);
    return withinCoordinateLimit(start, MaximumQueryCoordinateMeters) &&
           withinCoordinateLimit(end, MaximumQueryCoordinateMeters) && radiusMeters > 0 &&
           radiusMeters <= MaximumShapeCoordinateMeters && coversSupportSweep(state_->boxes, start, end, radiusMeters);
}

CollisionReading CollisionSnapshot::castSphere(world::Vector3Double startCenterMeters,
                                               world::Vector3Double endCenterMeters, double radiusMeters,
                                               CollisionSurface surface) const {
    const auto start = world::subtractVectors(startCenterMeters, state_->originMeters);
    const auto end = world::subtractVectors(endCenterMeters, state_->originMeters);
    const float radius = static_cast<float>(radiusMeters);
    if (!withinCoordinateLimit(start, MaximumQueryCoordinateMeters) ||
        !withinCoordinateLimit(end, MaximumQueryCoordinateMeters) || !(radius > 0) ||
        radiusMeters > MaximumShapeCoordinateMeters) {
        return {CollisionStatus::invalid, std::nullopt};
    }
    const auto& shape = surface == CollisionSurface::verifiedSupport ? state_->meshes.support : state_->meshes.matter;
    if (shape) {
        const auto direction = world::subtractVectors(end, start);
        const auto mesh = transformedMesh(shape.GetPtr());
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

    const double coverageRadius = std::max(radiusMeters, static_cast<double>(radius));
    return {coversSupportSweep(state_->boxes, start, end, coverageRadius) ? CollisionStatus::clear
                                                                          : CollisionStatus::unavailable,
            std::nullopt};
}

} // namespace derivean::engine::voxelCollision
