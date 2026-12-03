#include "physics/service/JoltResources.hpp"
#include "physics/fn/DebrisMass.hpp"
#include "voxel/type/Mesh.hpp"

#include <Jolt/Core/Factory.h>
#include <Jolt/Physics/Body/BodyLock.h>
#include <Jolt/Physics/Collision/Shape/OffsetCenterOfMassShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>
#include <Jolt/RegisterTypes.h>

#include <cstdarg>
#include <cstdio>

namespace derivean {
namespace {

void trace(const char* format, ...) {
    std::va_list args;
    va_start(args, format);
    std::vfprintf(stderr, format, args);
    va_end(args);
    std::fputc('\n', stderr);
}

class InitializeJolt {
public:
    InitializeJolt() {
        JPH::RegisterDefaultAllocator();
        JPH::Trace = trace;
        JPH::Factory::sInstance = &factory_;
        JPH::RegisterTypes();
    }
private:
    JPH::Factory factory_;
};

} // namespace

TerrainShape terrainShape(const Voxels& voxels, const ChunkCover* cover) {
    const std::vector<Bounds> boxes = mergeSolids(voxels);
    const bool hasCover = cover && !cover->empty();
    if (boxes.empty() && !hasCover) return {};
    const Cell origin = voxels.bounds.min;
    const Cell size = voxels.bounds.size();
    JPH::StaticCompoundShapeSettings settings;
    int shapeCount = 0;
    for (const Bounds box : boxes) {
        const Cell extent = box.size();
        const Cell minimum = box.min - origin;
        const JPH::Vec3 half = JPH::Vec3(float(extent.x), float(extent.y), float(extent.z)) * (0.5f * VoxelSize);
        const JPH::Vec3 position(float(minimum.x) * VoxelSize, float(minimum.y) * VoxelSize, float(minimum.z) * VoxelSize);
        settings.AddShape(position + half, JPH::Quat::sIdentity(), new JPH::BoxShape(half, 0.006f));
        ++shapeCount;
    }
    // Extrude solid/granular 1/16 SurfaceCover layers upward from their supporting voxel floor so
    // half.y >= (0.5 + 1/32)*VoxelSize (~66.4 mm > 6 mm Jolt convex radius) with zero 12.5 cm pop!
    if (hasCover && size.x == ChunkSide && size.y == ChunkSide && size.z == ChunkSide) {
        std::array<uint8_t, ChunkSide * ChunkSide> slice{};
        std::array<uint8_t, ChunkSide> yHasCover{};
        for (const auto& [idx, sc] : *cover) {
            if (sc.steps == 0 || materialInfo(sc.material).matter == Matter::Liquid) continue;
            const Cell local = coverOffset(idx);
            if (local.y < 0 || local.y >= ChunkSide) continue;
            const Material support = voxels[origin + local];
            if (!coverSupportedBy(support, sc.material)) continue;
            if (local.y + 1 < ChunkSide && voxels[origin + local + Cell{0, 1, 0}] != Material::Air) continue;
            yHasCover[size_t(local.y)] = 1;
        }
        for (int y = 0; y < ChunkSide; ++y) {
            if (!yHasCover[size_t(y)]) continue;
            slice.fill(0);
            for (const auto& [idx, sc] : *cover) {
                if (sc.steps == 0 || materialInfo(sc.material).matter == Matter::Liquid) continue;
                const Cell local = coverOffset(idx);
                if (local.y != y) continue;
                const Material support = voxels[origin + local];
                if (!coverSupportedBy(support, sc.material)) continue;
                if (local.y + 1 < ChunkSide && voxels[origin + local + Cell{0, 1, 0}] != Material::Air) continue;
                slice[size_t(local.z * ChunkSide + local.x)] = sc.steps;
            }
            for (int z = 0; z < ChunkSide; ++z) {
                for (int x = 0; x < ChunkSide; ++x) {
                    const uint8_t steps = slice[size_t(z * ChunkSide + x)];
                    if (steps == 0) continue;
                    int w = 1;
                    while (x + w < ChunkSide && slice[size_t(z * ChunkSide + x + w)] == steps) ++w;
                    int d = 1;
                    while (z + d < ChunkSide) {
                        bool ok = true;
                        for (int dx = 0; dx < w; ++dx) {
                            if (slice[size_t((z + d) * ChunkSide + x + dx)] != steps) { ok = false; break; }
                        }
                        if (!ok) break;
                        ++d;
                    }
                    for (int dz = 0; dz < d; ++dz)
                        for (int dx = 0; dx < w; ++dx)
                            slice[size_t((z + dz) * ChunkSide + x + dx)] = 0;
                    const float totalH = (1.0f + float(steps) / float(CoverSteps)) * VoxelSize;
                    const JPH::Vec3 half(float(w) * 0.5f * VoxelSize, totalH * 0.5f, float(d) * 0.5f * VoxelSize);
                    const JPH::Vec3 pos(float(x) * VoxelSize, float(y) * VoxelSize, float(z) * VoxelSize);
                    settings.AddShape(pos + half, JPH::Quat::sIdentity(), new JPH::BoxShape(half, 0.006f));
                    ++shapeCount;
                }
            }
        }
    }
    if (shapeCount == 0) return {};
    const auto shape = settings.Create();
    if (shape.HasError()) throw std::runtime_error(shape.GetError().c_str());
    return shape.Get();
}

JoltRuntime::JoltRuntime() {
    // Lives for the whole process and never unregisters: abandon() leaves nature.crew and the Jolt
    // job threads running until exit, so static destruction must not take Jolt's globals from them.
    static const auto* library = new InitializeJolt();
    (void)library;
    resources_ = std::make_unique<Resources>();
}

JoltRuntime::~JoltRuntime() = default;

void JoltRuntime::bindWorkers(core::Workers* workers) {
    if (resources_) resources_->jobs.bind(workers);
}

JPH::BodyID JoltRuntime::addTerrain(const Voxels& voxels, const ChunkCover* cover) {
    return addTerrain(terrainShape(voxels, cover), voxels.bounds.min);
}

JPH::BodyID JoltRuntime::addTerrain(const TerrainShape& shape, Cell origin) {
    if (!shape) return {};
    JPH::BodyCreationSettings settings(shape, meters(origin), JPH::Quat::sIdentity(), JPH::EMotionType::Static, TerrainLayer);
    settings.mFriction = 0.83f;
    return resources_->addBody(settings, JPH::EActivation::DontActivate);
}

JPH::BodyID JoltRuntime::addDebris(const VoxelPiece& piece) {
    return addDebris(piece, {asPosition(meters(piece.voxels.bounds.min)), {0.0f, 0.0f, 0.0f, 1.0f}}, {}, {});
}

JPH::BodyID JoltRuntime::addDebris(const VoxelPiece& piece, Pose pose, Position linearVel, Position angularVel) {
    const DebrisMass mass = debrisMassProperties(piece.voxels, piece.mass);
    const auto collider = terrainShape(piece.voxels);
    const TerrainShape shape = new JPH::OffsetCenterOfMassShape(collider, mass.center - collider->GetCenterOfMass());
    JPH::Quat q(pose.rotation[0], pose.rotation[1], pose.rotation[2], pose.rotation[3]);
    const float qLen = q.Length();
    q = qLen > 1e-6f ? (q / qLen) : JPH::Quat::sIdentity();
    JPH::BodyCreationSettings settings(
        shape,
        JPH::RVec3(pose.position[0], pose.position[1], pose.position[2]),
        q,
        JPH::EMotionType::Dynamic,
        MovingLayer);
    settings.mFriction = piece.friction;
    settings.mMotionQuality = JPH::EMotionQuality::LinearCast;
    settings.mOverrideMassProperties = JPH::EOverrideMassProperties::MassAndInertiaProvided;
    settings.mMassPropertiesOverride = mass.properties;
    settings.mMaxLinearVelocity = 45.0f;
    settings.mLinearVelocity = JPH::Vec3(float(linearVel[0]), float(linearVel[1]), float(linearVel[2]));
    settings.mAngularVelocity = JPH::Vec3(float(angularVel[0]), float(angularVel[1]), float(angularVel[2]));
    return resources_->addBody(settings, JPH::EActivation::Activate);
}

void JoltRuntime::removeBody(JPH::BodyID id) {
    resources_->halted.erase(id.GetIndexAndSequenceNumber());
    auto& bodies = resources_->system.GetBodyInterface();
    bodies.RemoveBody(id);
    bodies.DestroyBody(id);
}

void JoltRuntime::wakeDebris(Bounds area) {
    const JPH::AABox bounds(meters(area.min), meters(area.max));
    resources_->system.GetBodyInterface().ActivateBodiesInAABox(bounds, {}, DebrisOnly{});
}

void JoltRuntime::suspend(JPH::BodyID id, bool suspended) {
    auto& bodies = resources_->system.GetBodyInterface();
    auto& halted = resources_->halted;
    if (suspended) {
        // Jolt drops the velocities of a body that turns static.
        halted[id.GetIndexAndSequenceNumber()] = {bodies.GetLinearVelocity(id), bodies.GetAngularVelocity(id)};
        bodies.SetMotionType(id, JPH::EMotionType::Static, JPH::EActivation::DontActivate);
        return;
    }
    bodies.SetMotionType(id, JPH::EMotionType::Dynamic, JPH::EActivation::Activate);
    if (const auto motion = halted.find(id.GetIndexAndSequenceNumber()); motion != halted.end()) {
        bodies.SetLinearAndAngularVelocity(id, motion->second.first, motion->second.second);
        halted.erase(motion);
    }
}

Pose JoltRuntime::pose(JPH::BodyID id) const {
    JPH::RVec3 position;
    JPH::Quat rotation;
    resources_->system.GetBodyInterfaceNoLock().GetPositionAndRotation(id, position, rotation);
    return {asPosition(position), {rotation.GetX(), rotation.GetY(), rotation.GetZ(), rotation.GetW()}};
}

std::pair<Position, Position> JoltRuntime::bodyVelocity(JPH::BodyID id) const {
    if (const auto it = resources_->halted.find(id.GetIndexAndSequenceNumber()); it != resources_->halted.end()) {
        return {asPosition(JPH::RVec3(it->second.first)), asPosition(JPH::RVec3(it->second.second))};
    }
    const auto& bodies = resources_->system.GetBodyInterfaceNoLock();
    return {
        asPosition(JPH::RVec3(bodies.GetLinearVelocity(id))),
        asPosition(JPH::RVec3(bodies.GetAngularVelocity(id))),
    };
}

Position JoltRuntime::localCenterOfMass(JPH::BodyID id) const {
    const auto shape = resources_->system.GetBodyInterfaceNoLock().GetShape(id);
    return asPosition(JPH::RVec3(shape->GetCenterOfMass()));
}

std::pair<Position, Position> JoltRuntime::extent(JPH::BodyID id) const {
    JPH::BodyLockRead lock(resources_->system.GetBodyLockInterfaceNoLock(), id);
    const auto& box = lock.GetBody().GetWorldSpaceBounds();
    return {asPosition(JPH::RVec3(box.mMin)), asPosition(JPH::RVec3(box.mMax))};
}

std::pair<double, double> JoltRuntime::verticalExtent(JPH::BodyID id) const {
    JPH::BodyLockRead lock(resources_->system.GetBodyLockInterfaceNoLock(), id);
    const auto& box = lock.GetBody().GetWorldSpaceBounds();
    return {box.mMin.GetY(), box.mMax.GetY()};
}

} // namespace derivean
