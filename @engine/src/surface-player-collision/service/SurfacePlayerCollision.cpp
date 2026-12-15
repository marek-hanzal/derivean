#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#include <Jolt/Physics/Collision/Shape/CylinderShape.h>
#include <Jolt/Physics/Collision/Shape/RotatedTranslatedShape.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double tileWidthMeters = smallestSurfaceChunkMeters;
constexpr int tileWidthCells = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] glm::dvec2 chartPosition(JPH::RVec3Arg position) noexcept {
    return {position.GetX(), position.GetZ()};
}

[[nodiscard]] JPH::RVec3 joltPosition(glm::dvec3 coordinates) noexcept {
    return {coordinates.x, coordinates.y, coordinates.z};
}

[[nodiscard]] bool hitCeiling(const JPH::CharacterVirtual& character) noexcept {
    for (const auto& contact : character.GetActiveContacts()) {
        if (contact.mHadCollision && !contact.mWasDiscarded && contact.mSurfaceNormal.GetY() < 0.0f) {
            return true;
        }
    }
    return false;
}

} // namespace

struct SurfacePlayerCollision::Resources {
    std::shared_ptr<jolt::JoltLibrary> joltLibrary;
    TerrainLayers layers;
    JPH::TempAllocatorImplWithMallocFallback allocator{1024 * 1024};
    JPH::PhysicsSystem world;
    JPH::Ref<JPH::CharacterVirtual> character;
    JPH::BodyID terrainBody;
    SurfaceCollisionPatch patch;
    glm::ivec2 firstTile{};
    const SurfaceRelief* currentRelief = nullptr;
    std::uint64_t currentBaseRevision = 0U;
    std::uint64_t currentRevision = 0U;
    std::uint64_t currentLocalFlowRevision = 0U;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool invalidated = true;

    Resources() : joltLibrary(jolt::acquireSharedJoltLibrary()) {
        world.Init(64, 0, 64, 64, layers, layers, layers);
        // A flat foot leaves stair climbing to WalkStairs instead of rolling up a voxel on a round cap.
        const auto cylinder = new JPH::CylinderShape(0.5f * surfacePlayerHeightMeters, surfacePlayerRadiusMeters,
                                                     surfacePlayerSkinMeters);
        JPH::CharacterVirtualSettings settings;
        settings.mShape = new JPH::RotatedTranslatedShape({0.0f, 0.5f * surfacePlayerHeightMeters, 0.0f},
                                                          JPH::Quat::sIdentity(), cylinder);
        settings.mSupportingVolume = JPH::Plane(JPH::Vec3::sAxisY(), -surfacePlayerSkinMeters);
        settings.mCharacterPadding = surfacePlayerSkinMeters;
        settings.mCollisionTolerance = surfacePlayerContactToleranceMeters;
        settings.mMinTimeRemaining =
            static_cast<float>(surfacePlayerContactToleranceMeters /
                               (maximumCruiseMetersPerSecond + maximumVerticalFlightMetersPerSecond));
        settings.mPredictiveContactDistance = 2.0f * surfacePlayerSkinMeters;
        settings.mEnhancedInternalEdgeRemoval = true;
        character = new JPH::CharacterVirtual(&settings, JPH::RVec3::sZero(), JPH::Quat::sIdentity(), 0, &world);
    }

    ~Resources() {
        removeTerrain();
    }

    void removeTerrain() {
        if (!terrainBody.IsInvalid()) {
            auto& bodies = world.GetBodyInterface();
            bodies.RemoveBody(terrainBody);
            bodies.DestroyBody(terrainBody);
            terrainBody = JPH::BodyID{};
        }
    }

    void refreshTerrain(const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters,
                        glm::dvec2 center) {
        const LocalSurfaceFlowSnapshot* activeFlow =
            (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow))
                ? relief->localFlow.get()
                : nullptr;
        const auto baseRevision = relief ? relief->baseRevision : 0U;
        const auto revision = relief ? relief->revision : 0U;
        const auto localFlowRevision = activeFlow ? activeFlow->patchRevision : 0U;
        const bool sameFrameAndBase = !invalidated && baseRevision == currentBaseRevision && explorer.up == chartUp &&
                                      explorer.east == chartEast && radiusMeters == chartRadiusMeters &&
                                      ((relief == nullptr) == (currentRelief == nullptr));
        const auto minimum = glm::ivec2(glm::floor(center / tileWidthMeters)) - SurfaceCollisionPatch::reach;
        if (sameFrameAndBase && revision == currentRevision && localFlowRevision == currentLocalFlowRevision &&
            minimum == firstTile) {
            return;
        }
        const bool localFlowChanged = localFlowRevision != currentLocalFlowRevision;
        SurfaceCollisionPatch next;
        constexpr int width = SurfaceCollisionPatch::width;
        bool anyTileRebuilt = !sameFrameAndBase || minimum != firstTile;
        for (int south = 0; south < width; ++south) {
            for (int east = 0; east < width; ++east) {
                const auto coordinates = minimum + glm::ivec2{east, south};
                const auto previous = coordinates - firstTile;
                auto& tile = next.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)];
                const bool inPreviousWindow =
                    sameFrameAndBase && previous.x >= 0 && previous.x < width && previous.y >= 0 && previous.y < width;
                const bool tileTouchedByFlowChange =
                    localFlowChanged &&
                    (activeFlow == nullptr ||
                     chartBoundsOverlapLocalSurfaceFlow(
                         *activeFlow, explorer, radiusMeters, glm::dvec2(coordinates) * tileWidthMeters - 0.25,
                         glm::dvec2(coordinates + glm::ivec2{1, 1}) * tileWidthMeters + 0.25));
                if (inPreviousWindow && !tileTouchedByFlowChange) {
                    tile = patch.tiles[static_cast<std::size_t>(previous.y)][static_cast<std::size_t>(previous.x)];
                } else {
                    tile = readSurfaceCollisionTile(explorer, relief, radiusMeters, tileWidthCells * coordinates);
                    anyTileRebuilt = true;
                }
            }
        }
        if (!anyTileRebuilt) {
            currentRelief = relief;
            currentRevision = revision;
            currentLocalFlowRevision = localFlowRevision;
            return;
        }
        const auto shape = buildSurfaceCollisionPatch(next, allocator);
        const JPH::BodyCreationSettings settings(shape, {minimum.x * tileWidthMeters, 0.0, minimum.y * tileWidthMeters},
                                                 JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        const auto body = world.GetBodyInterface().CreateAndAddBody(settings, JPH::EActivation::DontActivate);
        if (body.IsInvalid()) {
            throw std::runtime_error("Jolt surface collision body capacity exhausted");
        }
        removeTerrain();
        terrainBody = body;
        patch = std::move(next);
        firstTile = minimum;
        currentRelief = relief;
        currentBaseRevision = baseRevision;
        currentRevision = revision;
        currentLocalFlowRevision = localFlowRevision;
        chartUp = explorer.up;
        chartEast = explorer.east;
        chartRadiusMeters = radiusMeters;
        invalidated = false;
        world.OptimizeBroadPhase();
    }
};

SurfacePlayerCollision::SurfacePlayerCollision() : resources_(std::make_unique<Resources>()) {
}

SurfacePlayerCollision::~SurfacePlayerCollision() = default;

void SurfacePlayerCollision::invalidateTerrain() noexcept {
    resources_->invalidated = true;
}

SurfacePlayerCollisionResult SurfacePlayerCollision::move(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                          double radiusMeters, glm::dvec3 feetMeters,
                                                          glm::dvec3 horizontalMetersPerSecond,
                                                          double flightPitchMetersPerSecond,
                                                          double verticalMetersPerSecond, bool jumping,
                                                          double gravityMetersPerSecondSquared, double seconds) {
    auto& resources = *resources_;
    const glm::dvec2 start{feetMeters.x, feetMeters.z};
    const glm::dvec2 travel = seconds * glm::dvec2{horizontalMetersPerSecond.x, horizontalMetersPerSecond.z};
    resources.refreshTerrain(explorer, relief, radiusMeters, start);
    auto& character = *resources.character;
    const float stepSeconds = static_cast<float>(seconds);
    const auto gravity = JPH::Vec3{0.0f, -static_cast<float>(gravityMetersPerSecondSquared), 0.0f};
    const auto horizontal = JPH::Vec3{static_cast<float>(horizontalMetersPerSecond.x), 0.0f,
                                      static_cast<float>(horizontalMetersPerSecond.z)};
    character.SetPosition(joltPosition(feetMeters));
    character.SetLinearVelocity(horizontal);
    character.RefreshContacts({}, {}, {}, {}, resources.allocator);
    if (explorer.flying) {
        const auto updateVertical = [&](float speed) {
            character.SetLinearVelocity(JPH::Vec3{0.0f, speed, 0.0f});
            character.Update(stepSeconds, JPH::Vec3::sZero(), {}, {}, {}, {}, resources.allocator);
        };
        character.Update(stepSeconds, JPH::Vec3::sZero(), {}, {}, {}, {}, resources.allocator);
        const double contactLift = character.GetPosition().GetY() - feetMeters.y;
        if (std::abs(contactLift) > surfacePlayerContactToleranceMeters) {
            updateVertical(static_cast<float>(-contactLift / seconds));
        }
        const auto reached = character.GetPosition();
        character.SetPosition(std::abs(reached.GetY() - feetMeters.y) > surfacePlayerContactToleranceMeters
                                  ? joltPosition(feetMeters)
                                  : JPH::RVec3{reached.GetX(), feetMeters.y, reached.GetZ()});
        const double distanceSquared = glm::dot(travel, travel);
        const double fraction =
            distanceSquared == 0.0
                ? 0.0
                : std::clamp(glm::dot(chartPosition(character.GetPosition()) - start, travel) / distanceSquared, 0.0,
                             1.0);
        const float verticalSpeed = static_cast<float>(verticalMetersPerSecond + fraction * flightPitchMetersPerSecond);
        if (verticalSpeed != 0.0f) {
            updateVertical(verticalSpeed);
        }
    } else {
        const bool grounded =
            character.GetGroundState() == JPH::CharacterBase::EGroundState::OnGround && verticalMetersPerSecond <= 0.0;
        const double previousSpeed = grounded ? (jumping ? jumpMetersPerSecond : 0.0) : verticalMetersPerSecond;
        const double verticalSpeed = previousSpeed - gravityMetersPerSecondSquared * seconds;
        JPH::CharacterVirtual::ExtendedUpdateSettings settings;
        const float stairHeight =
            maximumWalkingStepLayers * surfaceVoxelHeightMeters + surfacePlayerContactToleranceMeters;
        settings.mWalkStairsStepUp = grounded && !jumping ? JPH::Vec3{0.0f, stairHeight, 0.0f} : JPH::Vec3::sZero();
        settings.mStickToFloorStepDown = grounded && !jumping ? -settings.mWalkStairsStepUp : JPH::Vec3::sZero();
        const auto averageVerticalSpeed =
            grounded && !jumping ? 0.0f : static_cast<float>(0.5 * (previousSpeed + verticalSpeed));
        character.SetLinearVelocity(horizontal + JPH::Vec3{0.0f, averageVerticalSpeed, 0.0f});
        character.ExtendedUpdate(stepSeconds, gravity, settings, {}, {}, {}, {}, resources.allocator);
        const bool stopped = verticalSpeed > 0.0
                                 ? hitCeiling(character)
                                 : character.GetGroundState() == JPH::CharacterBase::EGroundState::OnGround;
        verticalMetersPerSecond = stopped ? 0.0 : verticalSpeed;
    }
    const auto position = character.GetPosition();
    return {{position.GetX(), position.GetY(), position.GetZ()},
            explorer.flying ? 0.0 : verticalMetersPerSecond,
            character.GetGroundState() == JPH::CharacterBase::EGroundState::OnGround};
}
} // namespace derivean::engine::surfaceExplorer
