#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/schema/SurfacePlayerCollisionResult.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#include <Jolt/Physics/Collision/Shape/CylinderShape.h>
#include <Jolt/Physics/Collision/Shape/RotatedTranslatedShape.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline JPH::Ref<JPH::CharacterVirtual> createJoltSurfaceCharacter(JPH::PhysicsSystem& world) {
    // A flat foot prevents unintended rolling on sharp micro-ledges while smoothly sliding along continuous slopes.
    const auto cylinder =
        new JPH::CylinderShape(0.5f * surfacePlayerHeightMeters, surfacePlayerRadiusMeters, surfacePlayerSkinMeters);
    JPH::CharacterVirtualSettings settings;
    settings.mShape = new JPH::RotatedTranslatedShape({0.0f, 0.5f * surfacePlayerHeightMeters, 0.0f},
                                                      JPH::Quat::sIdentity(), cylinder);
    settings.mSupportingVolume = JPH::Plane(JPH::Vec3::sAxisY(), -surfacePlayerSkinMeters);
    settings.mCharacterPadding = surfacePlayerSkinMeters;
    settings.mCollisionTolerance = surfacePlayerContactToleranceMeters;
    settings.mMinTimeRemaining = static_cast<float>(
        surfacePlayerContactToleranceMeters / (maximumCruiseMetersPerSecond + maximumVerticalFlightMetersPerSecond));
    settings.mPredictiveContactDistance = 2.0f * surfacePlayerSkinMeters;
    settings.mEnhancedInternalEdgeRemoval = true;
    return new JPH::CharacterVirtual(&settings, JPH::RVec3::sZero(), JPH::Quat::sIdentity(), 0, &world);
}

[[nodiscard]] inline bool hitJoltSurfaceCeiling(const JPH::CharacterVirtual& character) noexcept {
    bool ceilingContactDetected = false;
    for (const auto& contact : character.GetActiveContacts()) {
        ceilingContactDetected = branchlessMath::anyConditionBranchless(
            ceilingContactDetected,
            branchlessMath::allConditionsBranchless(contact.mHadCollision, !contact.mWasDiscarded,
                                                    contact.mSurfaceNormal.GetY() < 0.0f));
    }
    return ceilingContactDetected;
}

[[nodiscard]] inline SurfacePlayerCollisionResult stepJoltSurfaceCharacter(
    JPH::CharacterVirtual& character, JPH::TempAllocator& allocator, bool flying, bool wasGrounded,
    glm::dvec3 feetMeters, glm::dvec3 horizontalMetersPerSecond, double flightPitchMetersPerSecond,
    double verticalMetersPerSecond, bool jumping, double gravityMetersPerSecondSquared, double seconds) {
    const glm::dvec2 start{feetMeters.x, feetMeters.z};
    const glm::dvec2 travel = seconds * glm::dvec2{horizontalMetersPerSecond.x, horizontalMetersPerSecond.z};
    const float stepSeconds = static_cast<float>(seconds);
    const auto gravity = JPH::Vec3{0.0f, -static_cast<float>(gravityMetersPerSecondSquared), 0.0f};
    const auto horizontal = JPH::Vec3{static_cast<float>(horizontalMetersPerSecond.x), 0.0f,
                                      static_cast<float>(horizontalMetersPerSecond.z)};
    const auto joltFeet = JPH::RVec3{feetMeters.x, feetMeters.y, feetMeters.z};
    character.SetPosition(joltFeet);
    character.SetLinearVelocity(horizontal);
    character.RefreshContacts({}, {}, {}, {}, allocator);

    bool startedOnGround = false;
    bool endedOnGroundOrEdge = false;
    bool hitCeiling = false;
    double impactSpeedMetersPerSecond = 0.0;
    if (flying) {
        const auto updateVertical = [&](float speed) {
            character.SetLinearVelocity(JPH::Vec3{0.0f, speed, 0.0f});
            character.Update(stepSeconds, JPH::Vec3::sZero(), {}, {}, {}, {}, allocator);
        };
        character.Update(stepSeconds, JPH::Vec3::sZero(), {}, {}, {}, {}, allocator);
        const double contactLift = character.GetPosition().GetY() - feetMeters.y;
        if (std::abs(contactLift) > surfacePlayerContactToleranceMeters) {
            updateVertical(static_cast<float>(-contactLift / seconds));
        }
        const auto reached = character.GetPosition();
        character.SetPosition(std::abs(reached.GetY() - feetMeters.y) > surfacePlayerContactToleranceMeters
                                  ? joltFeet
                                  : JPH::RVec3{reached.GetX(), feetMeters.y, reached.GetZ()});
        const double distanceSquared = glm::dot(travel, travel);
        const auto reachedChart = glm::dvec2{character.GetPosition().GetX(), character.GetPosition().GetZ()};
        const double fraction = distanceSquared == 0.0
                                    ? 0.0
                                    : std::clamp(glm::dot(reachedChart - start, travel) / distanceSquared, 0.0, 1.0);
        const float verticalSpeed = static_cast<float>(verticalMetersPerSecond + fraction * flightPitchMetersPerSecond);
        if (verticalSpeed != 0.0f) {
            updateVertical(verticalSpeed);
        }
        endedOnGroundOrEdge = character.GetGroundState() == JPH::CharacterBase::EGroundState::OnGround;
    } else {
        const auto startGroundState = character.GetGroundState();
        const bool startDirectlyOnGround =
            startGroundState == JPH::CharacterBase::EGroundState::OnGround && verticalMetersPerSecond <= 0.0;
        // Leaving a ridge crest after a grounded step still allows StickToFloor to follow downward slopes smoothly.
        const bool steppedOffGroundedEdge =
            !startDirectlyOnGround && wasGrounded && verticalMetersPerSecond == 0.0 && !jumping;
        startedOnGround = startDirectlyOnGround || steppedOffGroundedEdge;
        const bool groundedForStep = startedOnGround && !jumping;
        const double previousSpeed =
            startDirectlyOnGround ? (jumping ? jumpMetersPerSecond : 0.0) : verticalMetersPerSecond;
        const double verticalSpeed = previousSpeed - gravityMetersPerSecondSquared * seconds;
        JPH::CharacterVirtual::ExtendedUpdateSettings settings;
        const float stairHeight =
            maximumWalkingStepLayers * surfaceVoxelHeightMeters + surfacePlayerContactToleranceMeters;
        const float stickToFloorDepthMeters =
            static_cast<float>(maximumWalkingStepHeightMeters + surfacePlayerContactToleranceMeters);
        settings.mWalkStairsStepUp =
            startDirectlyOnGround && !jumping ? JPH::Vec3{0.0f, stairHeight, 0.0f} : JPH::Vec3::sZero();
        settings.mStickToFloorStepDown =
            groundedForStep ? JPH::Vec3{0.0f, -stickToFloorDepthMeters, 0.0f} : JPH::Vec3::sZero();
        settings.mWalkStairsStepForwardTest = static_cast<float>(0.8 * surfaceVoxelHeightMeters);
        const auto averageVerticalSpeed =
            groundedForStep ? 0.0f : static_cast<float>(0.5 * (previousSpeed + verticalSpeed));
        character.SetLinearVelocity(horizontal + JPH::Vec3{0.0f, averageVerticalSpeed, 0.0f});
        character.ExtendedUpdate(stepSeconds, gravity, settings, {}, {}, {}, {}, allocator);
        if (groundedForStep && character.GetGroundState() != JPH::CharacterBase::EGroundState::OnGround) {
            character.StickToFloor(JPH::Vec3{0.0f, -stickToFloorDepthMeters, 0.0f}, {}, {}, {}, {}, allocator);
        }
        const auto endGroundState = character.GetGroundState();
        const bool endedDirectlyOnGround = endGroundState == JPH::CharacterBase::EGroundState::OnGround;
        const bool endedOnStepCorner =
            groundedForStep && endGroundState == JPH::CharacterBase::EGroundState::OnSteepGround;
        endedOnGroundOrEdge = endedDirectlyOnGround || endedOnStepCorner;
        impactSpeedMetersPerSecond =
            (!startedOnGround && endedDirectlyOnGround && verticalSpeed < 0.0) ? -verticalSpeed : 0.0;
        hitCeiling = hitJoltSurfaceCeiling(character);
        verticalMetersPerSecond = (verticalSpeed > 0.0 ? hitCeiling : endedDirectlyOnGround) ? 0.0 : verticalSpeed;
    }
    const auto position = character.GetPosition();
    return {{position.GetX(), position.GetY(), position.GetZ()},
            flying ? 0.0 : verticalMetersPerSecond,
            endedOnGroundOrEdge,
            startedOnGround,
            impactSpeedMetersPerSecond,
            hitCeiling};
}

} // namespace derivean::engine::surfaceExplorer
