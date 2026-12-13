#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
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
#include <map>
#include <stdexcept>
#include <utility>

namespace derivean::engine::surfaceExplorer {

namespace {

using TileCoordinates = std::pair<int, int>;
constexpr double tileWidthMeters = smallestSurfaceChunkMeters;
constexpr int tileWidthCells = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] glm::dvec2 chartPosition(JPH::RVec3Arg position) noexcept {
    return {position.GetX(), position.GetZ()};
}

[[nodiscard]] JPH::RVec3 joltPosition(glm::dvec3 coordinates) noexcept {
    return {coordinates.x, coordinates.y, coordinates.z};
}

[[nodiscard]] bool hitCeiling(const JPH::CharacterVirtual& character) noexcept {
    // CharacterVirtual 5.7.0 also retains predictive contacts. Only an actual downward-facing
    // contact cancels ascent, including when the head reaches a roof before the centre column does.
    for (const auto& contact : character.GetActiveContacts()) {
        if (contact.mHadCollision && !contact.mWasDiscarded && contact.mSurfaceNormal.GetY() < 0.0f) {
            return true;
        }
    }
    return false;
}

} // namespace

struct SurfacePlayerCollision::Resources {
    TerrainLayers layers;
    JPH::TempAllocatorImplWithMallocFallback allocator{1024 * 1024};
    JPH::PhysicsSystem world;
    JPH::Ref<JPH::CharacterVirtual> character;
    std::map<TileCoordinates, JPH::BodyID> tiles;
    const SurfaceRelief* currentRelief = nullptr;
    std::uint64_t currentRevision = 0;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool invalidated = true;

    Resources() {
        // A 4 m query square needs nine 2 m tiles at most.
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
        // Jolt's default 100 microsecond early exit discards up to 20 cm at maximum cruise.
        settings.mMinTimeRemaining =
            static_cast<float>(surfacePlayerContactToleranceMeters /
                               (maximumFlightMetersPerSecond + maximumVerticalFlightMetersPerSecond));
        // Keep predictive contacts inside half a horizontal voxel at the smallest scale.
        settings.mPredictiveContactDistance = 2.0f * surfacePlayerSkinMeters;
        settings.mEnhancedInternalEdgeRemoval = true;
        character = new JPH::CharacterVirtual(&settings, JPH::RVec3::sZero(), JPH::Quat::sIdentity(), 0, &world);
    }

    ~Resources() {
        clearTerrain();
    }

    void removeBody(JPH::BodyID body) {
        auto& bodies = world.GetBodyInterface();
        bodies.RemoveBody(body);
        bodies.DestroyBody(body);
    }

    void clearTerrain() {
        for (const auto& [coordinates, body] : tiles) {
            removeBody(body);
        }
        tiles.clear();
    }

    [[nodiscard]] JPH::BodyID addStaticBody(const JPH::Shape* shape, JPH::RVec3Arg position) {
        const JPH::BodyCreationSettings settings(shape, position, JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        const auto body = world.GetBodyInterface().CreateAndAddBody(settings, JPH::EActivation::DontActivate);
        if (body.IsInvalid()) {
            throw std::runtime_error("Jolt surface collision body capacity exhausted");
        }
        return body;
    }

    void refreshTerrain(const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters,
                        glm::dvec2 center) {
        bool terrainChanged = false;
        const auto revision = relief ? relief->revision : 0;
        if (invalidated || relief != currentRelief || revision != currentRevision || explorer.up != chartUp ||
            explorer.east != chartEast || radiusMeters != chartRadiusMeters) {
            clearTerrain();
            currentRelief = relief;
            currentRevision = revision;
            chartUp = explorer.up;
            chartEast = explorer.east;
            chartRadiusMeters = radiusMeters;
            invalidated = false;
            terrainChanged = true;
        }
        constexpr double margin = surfaceCollisionTileMarginMeters;
        const auto minimum = glm::ivec2(glm::floor((center - margin) / tileWidthMeters));
        const auto maximum = glm::ivec2(glm::floor((center + margin) / tileWidthMeters));
        for (auto tile = tiles.begin(); tile != tiles.end();) {
            const auto [east, south] = tile->first;
            if (east < minimum.x || east > maximum.x || south < minimum.y || south > maximum.y) {
                removeBody(tile->second);
                tile = tiles.erase(tile);
                terrainChanged = true;
            } else {
                ++tile;
            }
        }
        for (int south = minimum.y; south <= maximum.y; ++south) {
            for (int east = minimum.x; east <= maximum.x; ++east) {
                const TileCoordinates coordinates{east, south};
                if (tiles.contains(coordinates)) {
                    continue;
                }
                const auto shape =
                    buildSurfaceCollisionTile(explorer, relief, radiusMeters, tileWidthCells * glm::ivec2{east, south});
                tiles.emplace(coordinates,
                              addStaticBody(shape, {east * tileWidthMeters, 0.0, south * tileWidthMeters}));
                terrainChanged = true;
            }
        }
        // This is a query-only world. Reclaim old broad-phase nodes when static tiles change,
        // since a dynamic world update does not do it for us.
        if (terrainChanged) {
            world.OptimizeBroadPhase();
        }
    }
};

SurfacePlayerCollision::SurfacePlayerCollision() {
    static const JoltLibrary library;
    resources_ = std::make_unique<Resources>();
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
        // Run both axes through Jolt. Only the completed forward motion contributes pitch lift.
        const auto updateVertical = [&](float speed) {
            character.SetLinearVelocity(JPH::Vec3{0.0f, speed, 0.0f});
            character.Update(stepSeconds, JPH::Vec3::sZero(), {}, {}, {}, {}, resources.allocator);
        };
        character.Update(stepSeconds, JPH::Vec3::sZero(), {}, {}, {}, {}, resources.allocator);
        const double contactLift = character.GetPosition().GetY() - feetMeters.y;
        if (std::abs(contactLift) > surfacePlayerContactToleranceMeters) {
            // A corner can lift the character during separation. Verify with a Jolt sweep that
            // the new horizontal position is reachable at the original flight height.
            updateVertical(static_cast<float>(-contactLift / seconds));
        }
        // Never accumulate residual separation across alternating floors and ceilings.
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
        // The average speed integrates constant gravity over a step; retain the final speed for the next step.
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
