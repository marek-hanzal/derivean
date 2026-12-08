#include "player/locomotion/fn/StepPlayerOnFoot.hpp"

#include "player/contact/fn/MergeCapsuleLiquidContact.hpp"
#include "player/contact/fn/RefineCapsuleLiquidContact.hpp"
#include "player/locomotion/fn/StepPlayerSwimming.hpp"
#include "player/contact/fn/SampleCapsuleHeightPatch.hpp"
#include "player/contact/fn/SampleSweptCapsuleWaveHeightPatch.hpp"
#include "player/contact/fn/SweepCapsuleHorizontal.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "player/locomotion/fn/ReprojectYawAfterAnchorTransport.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

void stepPlayerOnFoot(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    const PlayerMovementFrame& frame
) {
    auto& cameraState = worldState.cameraState;
    auto& locomotionState = worldState.playerLocomotion;
    const auto& probe = worldState.latestSurfaceProbeResult;

    // Walk & Swim Mode: authoritative gravity, continuous density-coupled Archimedes buoyancy + 3D swimming/diving
    // in mobile liquids, Space jumping, 0.28 m step-up & floor-stick, and swept 32x32 capsule collision (#110, #127).
    const float gravity = static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
    const CapsuleHeightSample startSolid = sampleCapsuleSolidPatch(
        probe, frame.startEastMeters, frame.startNorthMeters, kPlayerCapsuleRadiusMeters, frame.feetHeightMeters + kPlayerStepUpHeightMeters
    );
    CapsuleHeightSample startSurface = sampleCapsuleSurfacePatch(
        probe, frame.startEastMeters, frame.startNorthMeters, kPlayerCapsuleRadiusMeters, frame.feetHeightMeters
    );
    refineCapsuleLiquidContact(probe, frame.startEastMeters, frame.startNorthMeters, kPlayerCapsuleRadiusMeters, startSurface, frame.feetHeightMeters);
    const bool unpositionedProbeHasLiquid = probe.patchValidFlag < 0.5f && probe.footSolidFraction < 0.60f;
    float unpositionedLiquidDepthMeters = 0.0f;
    if (unpositionedProbeHasLiquid) {
        unpositionedLiquidDepthMeters = probe.footMobileFluidDepthMeters;
        if (unpositionedLiquidDepthMeters <= kLiquidSurfaceSeparationThresholdMeters) {
            unpositionedLiquidDepthMeters = probe.fluidDepthMeters > kLiquidSurfaceSeparationThresholdMeters
                ? probe.fluidDepthMeters : 4.0f;
        }
        CapsuleHeightSample unpositionedContact{};
        includeLiquidColumn(unpositionedContact, frame.groundHeightMeters, unpositionedLiquidDepthMeters, frame.feetHeightMeters);
        startSurface.contactedLiquidSurfaceHeightMeters = std::max(
            startSurface.contactedLiquidSurfaceHeightMeters, unpositionedContact.contactedLiquidSurfaceHeightMeters
        );
    }
    const float currentSurfaceHeightMeters =
        (startSurface.hasSample && startSurface.isFullyCovered
             ? std::max(frame.groundHeightMeters, startSurface.maxHeightMeters)
             : frame.groundHeightMeters) +
        frame.waveRiseLeadMeters;
    // Horizontal drag and current require contact with measured liquid. The predicted crest below
    // is used for vertical response and clearance while the next GPU probe is pending.
    const bool touchesLiquidAtStart = std::isfinite(startSurface.contactedLiquidSurfaceHeightMeters);
    const float startSubmergeDepthMeters = touchesLiquidAtStart
        ? startSurface.contactedLiquidSurfaceHeightMeters - frame.feetHeightMeters : 0.0f;
    const float liquidDrag = std::max(0.45f, 1.0f - 0.45f * std::min(startSubmergeDepthMeters, 1.4f));

    float moveSpeed = command.sprintHeld ? kPlayerSprintSpeedMetersPerSecond : kPlayerWalkSpeedMetersPerSecond;
    if (command.boostHeld) {
        moveSpeed *= kPlayerFootBoostMultiplier;
    }
    moveSpeed *= liquidDrag;

    glm::vec3 wishHorizontal = frame.horizontalForwardDirection * command.forwardInput + frame.rightDirection * command.rightInput;
    const float wishLength = glm::length(wishHorizontal);
    if (wishLength > 1.0f) {
        wishHorizontal /= wishLength;
    }
    float velocityEastMetersPerSecond = wishHorizontal.x * moveSpeed;
    float velocityNorthMetersPerSecond = -wishHorizontal.z * moveSpeed;

    // Couple live GPU surface current drift when wading or swimming in mobile liquid.
    if (touchesLiquidAtStart) {
        velocityEastMetersPerSecond += std::clamp(probe.footFlowVelocityEastMetersPerSecond * 0.55f, -3.5f, 3.5f);
        velocityNorthMetersPerSecond += std::clamp(probe.footFlowVelocityNorthMetersPerSecond * 0.55f, -3.5f, 3.5f);
    }

    float deltaEastMeters = velocityEastMetersPerSecond * frame.stepDeltaSeconds;
    float deltaNorthMeters = velocityNorthMetersPerSecond * frame.stepDeltaSeconds;
    const float maximumClimbableHeightMeters = frame.feetHeightMeters + kPlayerStepUpHeightMeters;
    const bool hasHorizontalMovement =
        (std::abs(deltaEastMeters) > 1.0e-6f || std::abs(deltaNorthMeters) > 1.0e-6f);
    CapsuleHeightSample finalSolid = startSolid;
    if (hasHorizontalMovement) {
        sweepCapsuleHorizontal(probe, frame.startEastMeters, frame.startNorthMeters, deltaEastMeters, deltaNorthMeters, maximumClimbableHeightMeters, true, finalSolid);
    }

    const float destinationEastMeters = frame.startEastMeters + deltaEastMeters;
    const float destinationNorthMeters = frame.startNorthMeters + deltaNorthMeters;
    const bool movedHorizontally =
        (std::abs(deltaEastMeters) > 1.0e-6f || std::abs(deltaNorthMeters) > 1.0e-6f);
    CapsuleHeightSample finalSurface = startSurface;
    if (movedHorizontally) {
        finalSurface = sampleCapsuleSurfacePatch(probe, destinationEastMeters, destinationNorthMeters, kPlayerCapsuleRadiusMeters);
        refineCapsuleLiquidContact(probe, destinationEastMeters, destinationNorthMeters, kPlayerCapsuleRadiusMeters, finalSurface);
    }
    const CapsuleHeightSample sweptWalkWave = movedHorizontally
        ? sampleSweptCapsuleWaveHeightPatch(
              probe,
              frame.startEastMeters,
              frame.startNorthMeters,
              destinationEastMeters,
              destinationNorthMeters,
              kPlayerCapsuleRadiusMeters,
              maximumClimbableHeightMeters
          )
        : startSurface;
    // A positioned patch can confirm liquid at the destination. Its old foot sample cannot fill gaps in coverage.
    const bool footprintContainsLiquid = finalSurface.liquidDepthMeters > kLiquidSurfaceSeparationThresholdMeters;
    const float effectiveLiquidDepthMeters = footprintContainsLiquid
        ? finalSurface.liquidDepthMeters : unpositionedLiquidDepthMeters;
    const bool destinationHasMobileLiquid = footprintContainsLiquid || unpositionedProbeHasLiquid;
    const float rawDestinationSurfaceHeightMeters = finalSurface.hasSample
        ? (finalSurface.isFullyCovered ? finalSurface.maxHeightMeters : std::max(frame.groundHeightMeters, finalSurface.maxHeightMeters))
        : frame.groundHeightMeters;
    const float sweptSurfaceHeightMeters = sweptWalkWave.hasSample
        ? std::max(rawDestinationSurfaceHeightMeters, sweptWalkWave.maxHeightMeters)
        : rawDestinationSurfaceHeightMeters;
    const float predictedLiquidSurfaceHeightMeters = (footprintContainsLiquid
        ? finalSurface.liquidSurfaceHeightMeters
        : sweptSurfaceHeightMeters) + frame.waveRiseLeadMeters;
    const float contactSurfaceHeightMeters = footprintContainsLiquid
        ? predictedLiquidSurfaceHeightMeters
        : std::max(currentSurfaceHeightMeters, predictedLiquidSurfaceHeightMeters);
    const bool inLiquidColumn =
        destinationHasMobileLiquid && (effectiveLiquidDepthMeters > kLiquidSurfaceSeparationThresholdMeters) &&
        (frame.feetHeightMeters <= contactSurfaceHeightMeters + 0.08f);

    float nextFeetHeightMeters = frame.feetHeightMeters;
    if (inLiquidColumn) {
        // The measured liquid height and depth describe the same column at the same instant.
        // Predicting the rising free surface only affects liquid contact and the response to it.
        const float measuredLiquidSurfaceHeightMeters = footprintContainsLiquid
            ? finalSurface.liquidSurfaceHeightMeters
            : frame.groundHeightMeters;
        const float measuredBedHeightMeters = measuredLiquidSurfaceHeightMeters - effectiveLiquidDepthMeters;
        const float solidSupportHeightMeters = finalSolid.hasSample && finalSolid.maxHeightMeters <= maximumClimbableHeightMeters
            ? std::max(finalSolid.maxHeightMeters, measuredBedHeightMeters)
            : measuredBedHeightMeters;
        nextFeetHeightMeters = stepPlayerSwimming(
            locomotionState, probe, command, frame, gravity, predictedLiquidSurfaceHeightMeters,
            sweptSurfaceHeightMeters, solidSupportHeightMeters
        );
    } else {
        locomotionState.isIntentionallySubmerged = false;
        // Solid-ground Walk/Jump/Gravity/Step-up.
        const bool atSampledFootPosition =
            std::abs(destinationEastMeters - probe.patchCenterEastMeters) <= 1.0e-4f &&
            std::abs(destinationNorthMeters - probe.patchCenterNorthMeters) <= 1.0e-4f;
        float effectiveSolidGroundHeightMeters = frame.groundHeightMeters;
        if (!atSampledFootPosition && finalSolid.hasSample && finalSolid.isFullyCovered &&
            finalSolid.maxHeightMeters <= maximumClimbableHeightMeters) {
            effectiveSolidGroundHeightMeters = finalSolid.maxHeightMeters;
        } else if (std::isfinite(probe.footCenterSurfaceHeightMeters) && probe.patchValidFlag >= 0.5f) {
            // If solid terrain dynamically rises > 0.28 m directly beneath the player center, lift cleanly (#127).
            effectiveSolidGroundHeightMeters = std::max(effectiveSolidGroundHeightMeters, probe.footCenterSurfaceHeightMeters);
        }
        if (finalSolid.hasSample && finalSolid.maxHeightMeters <= maximumClimbableHeightMeters) {
            effectiveSolidGroundHeightMeters = std::max(effectiveSolidGroundHeightMeters, finalSolid.maxHeightMeters);
        }

        const bool wasGrounded =
            locomotionState.isGrounded || (frame.feetHeightMeters <= effectiveSolidGroundHeightMeters + 0.08f && locomotionState.verticalVelocityMetersPerSecond <= 0.15f);

        bool jumpedThisFrame = false;
        if (command.jumpPressed && wasGrounded) {
            locomotionState.verticalVelocityMetersPerSecond = kPlayerJumpSpeedMetersPerSecond;
            locomotionState.isGrounded = false;
            jumpedThisFrame = true;
        }

        if (!jumpedThisFrame && wasGrounded && std::abs(effectiveSolidGroundHeightMeters - frame.feetHeightMeters) <= kPlayerStickToFloorStepDownMeters) {
            nextFeetHeightMeters = effectiveSolidGroundHeightMeters;
            locomotionState.verticalVelocityMetersPerSecond = 0.0f;
            locomotionState.isGrounded = true;
        } else {
            locomotionState.verticalVelocityMetersPerSecond =
                std::max(locomotionState.verticalVelocityMetersPerSecond - gravity * frame.stepDeltaSeconds, -65.0f);
            nextFeetHeightMeters = frame.feetHeightMeters + locomotionState.verticalVelocityMetersPerSecond * frame.stepDeltaSeconds;
            if (nextFeetHeightMeters <= effectiveSolidGroundHeightMeters) {
                nextFeetHeightMeters = effectiveSolidGroundHeightMeters;
                locomotionState.verticalVelocityMetersPerSecond = 0.0f;
                locomotionState.isGrounded = true;
            } else {
                locomotionState.isGrounded = false;
            }
        }
    }

    if (std::abs(deltaEastMeters) > 0.0f || std::abs(deltaNorthMeters) > 0.0f) {
        world::moveSurfaceCameraAndReanchor(worldState, deltaEastMeters, deltaNorthMeters, 0.0f);
        cameraState.surfaceYawRadians = reprojectYawAfterAnchorTransport(
            cameraState.surfaceYawRadians,
            frame.previousEastAxis,
            frame.previousNorthAxis,
            worldState.surfaceAnchor.eastAxis,
            worldState.surfaceAnchor.northAxis
        );
    }
    cameraState.surfacePositionMeters.y = nextFeetHeightMeters + frame.eyeHeightMeters;
}

} // namespace derivean::engine::player
