#include "physics/service/JoltResources.hpp"

#include <Jolt/Physics/Body/BodyLock.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/CollisionCollectorImpl.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/ShapeCast.h>

#include <cmath>

namespace derivean {
namespace {

constexpr float Reach = 6.0f;

} // namespace

std::optional<RayHit> JoltRuntime::aim(Position direction) const {
    auto& physics = resources_->system;
    const Position from = eye();
    const JPH::Vec3 vector{float(direction[0]), float(direction[1]), float(direction[2])};
    if (vector.IsNearZero()) return std::nullopt;
    const JPH::RRayCast ray(JPH::RVec3(from[0], from[1], from[2]), vector.Normalized() * Reach);
    JPH::RayCastResult hit;
    if (!physics.GetNarrowPhaseQuery().CastRay(ray, hit, {}, {},
            JPH::IgnoreSingleBodyFilter(resources_->walker->GetInnerBodyID()))) return std::nullopt;
    const JPH::BodyLockRead lock(physics.GetBodyLockInterface(), hit.mBodyID);
    if (!lock.Succeeded()) return std::nullopt;
    const auto& body = lock.GetBody();
    const auto contact = ray.GetPointOnRay(hit.mFraction);
    const auto normal = body.GetWorldSpaceSurfaceNormal(hit.mSubShapeID2, contact);
    const auto inside = contact - JPH::RVec3(normal) * 0.001;
    Cell voxel{int(std::floor(inside.GetX() / VoxelSize)), int(std::floor(inside.GetY() / VoxelSize)),
               int(std::floor(inside.GetZ() / VoxelSize))};
    const bool isTerrain = body.GetObjectLayer() == TerrainLayer;
    Cell face{};
    if (isTerrain) {
        // Clamp reconstructed voxel strictly inside the exact solid BoxShape hit by the ray so rays grazing
        // a corner/edge with Jolt's convex radius never spill into adjacent Air (DREV-049).
        JPH::SubShapeID remainder;
        const JPH::AABox box = body.GetTransformedShape()
            .GetSubShapeTransformedShape(hit.mSubShapeID2, remainder)
            .GetWorldSpaceBounds();
        const int minX = int(std::round(double(box.mMin.GetX()) / double(VoxelSize)));
        const int minY = int(std::round(double(box.mMin.GetY()) / double(VoxelSize)));
        const int minZ = int(std::round(double(box.mMin.GetZ()) / double(VoxelSize)));
        const int maxX = std::max(minX, int(std::round(double(box.mMax.GetX()) / double(VoxelSize))) - 1);
        // Extruded 1/16 SurfaceCover colliders span [y, y + 1 + steps/16] voxels; map both integer
        // boxes [y, y + h] and fractional cover tops (steps in 1..15) cleanly back to supporting y.
        const int maxY = std::max(minY, int(std::floor(double(box.mMax.GetY()) / double(VoxelSize) + 0.02)) - 1);
        const int maxZ = std::max(minZ, int(std::round(double(box.mMax.GetZ()) / double(VoxelSize))) - 1);
        voxel.x = std::clamp(voxel.x, minX, maxX);
        voxel.y = std::clamp(voxel.y, minY, maxY);
        voxel.z = std::clamp(voxel.z, minZ, maxZ);

        // Deterministic unit face normal from dominant surface normal axis (tie-break: y > x > z).
        const float ax = std::abs(normal.GetX()), ay = std::abs(normal.GetY()), az = std::abs(normal.GetZ());
        if (ay >= ax && ay >= az) face = {0, normal.GetY() >= 0.0f ? 1 : -1, 0};
        else if (ax >= az) face = {normal.GetX() >= 0.0f ? 1 : -1, 0, 0};
        else face = {0, 0, normal.GetZ() >= 0.0f ? 1 : -1};
    } else {
        const JPH::RVec3 outside = contact + JPH::RVec3(normal) * 0.001;
        face = cellAt(asPosition(outside)) - voxel;
    }
    return RayHit{voxel, isTerrain, face};
}

std::optional<std::pair<Position, Position>> JoltRuntime::aimContact(Position direction, float maxDistance) const {
    auto& physics = resources_->system;
    const Position from = eye();
    const JPH::Vec3 vector{float(direction[0]), float(direction[1]), float(direction[2])};
    if (vector.IsNearZero() || maxDistance <= 0.0f) return std::nullopt;
    const JPH::RRayCast ray(JPH::RVec3(from[0], from[1], from[2]), vector.Normalized() * maxDistance);
    JPH::RayCastResult hit;
    if (!physics.GetNarrowPhaseQuery().CastRay(ray, hit, {}, {},
            JPH::IgnoreSingleBodyFilter(resources_->walker->GetInnerBodyID()))) return std::nullopt;
    const JPH::BodyLockRead lock(physics.GetBodyLockInterface(), hit.mBodyID);
    if (!lock.Succeeded()) return std::nullopt;
    const auto contact = ray.GetPointOnRay(hit.mFraction);
    const auto normal = lock.GetBody().GetWorldSpaceSurfaceNormal(hit.mSubShapeID2, contact);
    return std::pair<Position, Position>{asPosition(contact), {double(normal.GetX()), double(normal.GetY()), double(normal.GetZ())}};
}

std::optional<MovingContact> JoltRuntime::sweepMoving(Position from, Position to, double half) const {
    const JPH::Vec3 delta(float(to[0] - from[0]), float(to[1] - from[1]), float(to[2] - from[2]));
    if (delta.LengthSq() < 1e-12f) return std::nullopt;
    const JPH::RVec3 start(from[0], from[1], from[2]);
    const auto cast = JPH::RShapeCast(resources_->parcelCube, JPH::Vec3::sReplicate(float(2 * half)),
                                    JPH::RMat44::sTranslation(start), delta);
    JPH::ClosestHitCollisionCollector<JPH::CastShapeCollector> hits;
    resources_->system.GetNarrowPhaseQuery().CastShape(cast, {}, start, hits, {}, DebrisOnly{});
    if (!hits.HadHit()) return std::nullopt;
    const auto& hit = hits.mHit;
    const auto normal = (-hit.mPenetrationAxis).NormalizedOr(JPH::Vec3::sAxisY());
    if (delta.Dot(normal) >= 0) return std::nullopt;
    const auto velocity = hit.mBodyID2 == resources_->walker->GetInnerBodyID()
        ? resources_->walker->GetLinearVelocity()
        : resources_->system.GetBodyInterface().GetPointVelocity(hit.mBodyID2, cast.GetPointOnRay(hit.mFraction));
    return MovingContact{hit.mFraction, {normal.GetX(), normal.GetY(), normal.GetZ()},
                         {velocity.GetX(), velocity.GetY(), velocity.GetZ()}};
}

bool JoltRuntime::overlapsMovingVoxel(Cell point) const {
    const JPH::RVec3 center = meters(point) + JPH::RVec3::sReplicate(VoxelSize * 0.5);
    JPH::AnyHitCollisionCollector<JPH::CollideShapeCollector> hits;
    resources_->system.GetNarrowPhaseQuery().CollideShape(resources_->parcelCube,
        JPH::Vec3::sReplicate(VoxelSize * 0.98f), JPH::RMat44::sTranslation(center), {}, center, hits, {}, DebrisOnly{});
    return hits.HadHit();
}

} // namespace derivean
