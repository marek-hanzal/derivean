#include "player/locomotion/fn/StepPlayerFlight.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "player/contact/fn/SampleCapsuleHeightPatch.hpp"
#include "player/contact/fn/SampleSweptCapsuleWaveHeightPatch.hpp"
#include "player/contact/fn/SweepCapsuleHorizontal.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "player/locomotion/fn/ComputeSafeUnprobedFlightFeetElevation.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "player/locomotion/fn/ReprojectYawAfterAnchorTransport.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "horizon/fn/ComputePlanetarySurfaceReliefEnvelope.hpp"
#include "horizon/type/SurfaceReliefEnvelope.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

namespace {

constexpr float kFlyFloorClearanceMeters = 0.18f;
constexpr float kFlyCliffThresholdAboveFeetMeters = 0.50f;
constexpr float kNearGroundFinePatchHeightMeters = 15.0f;
constexpr float kNearGroundProbeLatencyMarginMeters = 0.18f;
// Fine +/-2.0 m patch half-span minus 0.32 m capsule radius minus 0.18 m 1-frame latency margin = 1.50 m/frame.
constexpr float kNearGroundFineStepCapMeters =
    gpu::kGpuSurfaceProbeFinePatchHalfSpanMeters - kPlayerCapsuleRadiusMeters - kNearGroundProbeLatencyMarginMeters;
// Coarse +/-16.0 m max-pooled patch half-span minus 0.32 m capsule radius = 15.68 m/frame.
// Keeps the circular capsule 100% inside verified coarse coverage AND bounds sweepCapsuleHorizontal substep
// size to <= 15.68 / 256 = 0.06125 m (< 0.5 * 0.125 m D0 voxel), preventing thin-cliff tunneling (#120).
constexpr float kCoarsePatchVerifiedStepCapMeters =
    gpu::kGpuSurfaceProbeCoarsePatchHalfSpanMeters - kPlayerCapsuleRadiusMeters;
// Vertical climb/descent cap inside the terrain elevation envelope (descent is strictly clamped by localFloorY).
constexpr float kTerrainEnvelopeVerticalStepCapMeters = 350.0f;
// Above the planetary terrain envelope (inside <= 40 km local surface domain band), cap per-frame step to
// 48 D3 cells (3,072 m = 18.75% of D3 half-extent 16,384 m) so live reanchors retain > 81% D3 overlap (#120).
constexpr float kHighAltitudeLocalDomainStepCapMeters =
    48.0f * gpu::gpuSurfaceDomainSpacingMeters[3U];
// Above local surface domains (> 40 km orbital space), cap per-frame step to maxFlyAltitude / 120 (250,000 m,
// crossing 30,000 km in 2 s @ 60 Hz and < 2.3 deg Earth central angle per frame for exact anchor parallel transport).
constexpr float kOrbitalFlightStepCapMeters =
    static_cast<float>(gpu::gpuSurfaceMaxFlyAltitudeMeters / 120.0);

} // namespace

float computeSafeUnprobedFlightFeetElevationMeters(
    const world::SimulationWorldState& worldState,
    float localGroundElevationMeters
) noexcept {
    const world::SurfaceReliefEnvelope envelope = world::computePlanetarySurfaceReliefEnvelope(worldState);
    const float maxTerrainElevationMeters = std::max(
        static_cast<float>(envelope.maxSurfaceElevationMeters),
        localGroundElevationMeters
    );
    return maxTerrainElevationMeters + kFlyFloorClearanceMeters + kFlyCliffThresholdAboveFeetMeters;
}

void stepPlayerFlight(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    const PlayerMovementFrame& frame
) {
    auto& cameraState = worldState.cameraState;
    auto& locomotionState = worldState.playerLocomotion;
    const auto& probe = worldState.latestSurfaceProbeResult;

    const float predictedFootSurfaceHeightMeters = std::isfinite(probe.playerFootSurfaceHeightMeters)
        ? probe.playerFootSurfaceHeightMeters + frame.waveRiseLeadMeters
        : frame.groundHeightMeters;
    // Original DeRivean 3D flight with swept solid-cliff collision & swept wave-crest clearance (#110, #127).
    locomotionState.verticalVelocityMetersPerSecond = 0.0f;
    locomotionState.isGrounded = false;
    locomotionState.isIntentionallySubmerged = false;

    glm::vec3 thrust{0.0f, command.ascendInput, 0.0f};
    thrust += frame.forwardDirection * command.forwardInput;
    thrust += frame.rightDirection * command.rightInput;
    const float thrustLength = glm::length(thrust);

    const float altitudeAboveGround = std::max(0.0f, frame.feetHeightMeters - frame.groundHeightMeters);
    const float safeUnprobedFeetHeightMeters = computeSafeUnprobedFlightFeetElevationMeters(worldState, frame.groundHeightMeters);
    const float orbitalFlightFeetHeightMeters = std::max(
        safeUnprobedFeetHeightMeters,
        static_cast<float>(gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters)
    );
    const bool startsAboveTerrainEnvelope = (frame.feetHeightMeters > safeUnprobedFeetHeightMeters);

    const float baseCruiseSpeedMetersPerSecond = std::max(kPlayerFlySpeedMetersPerSecond, cameraState.surfaceMoveSpeedMetersPerSecond);
    float speed = baseCruiseSpeedMetersPerSecond;
    if (command.boostHeld) {
        const float altitudeScale = 1.0f + altitudeAboveGround / 1000.0f;
        speed = std::max(
            kPlayerBoostFlySpeedMetersPerSecond * std::min(altitudeScale, 60.0f),
            altitudeAboveGround * 0.90f
        );
    } else if (altitudeAboveGround > 250.0f) {
        speed = std::max(baseCruiseSpeedMetersPerSecond, altitudeAboveGround * 0.45f);
    }

    if (thrustLength > 1.0e-4f) {
        const glm::vec3 normalizedThrust = thrust / std::max(1.0f, thrustLength);
        float perFrameStepCap = kTerrainEnvelopeVerticalStepCapMeters;
        if (startsAboveTerrainEnvelope) {
            perFrameStepCap = (frame.feetHeightMeters > orbitalFlightFeetHeightMeters)
                ? kOrbitalFlightStepCapMeters
                : kHighAltitudeLocalDomainStepCapMeters;
        } else if (altitudeAboveGround < kNearGroundFinePatchHeightMeters) {
            perFrameStepCap = kNearGroundFineStepCapMeters;
        }
        glm::vec3 displacement = normalizedThrust * std::min(speed * frame.stepDeltaSeconds, perFrameStepCap);
        float deltaEastMeters = displacement.x;
        float deltaNorthMeters = -displacement.z;
        float deltaUpMeters = displacement.y;

        // Leaving verified collision coverage is provably safe ONLY when the entire frame segment
        // [frame.feetHeightMeters, frame.feetHeightMeters + deltaUpMeters] stays strictly above safeUnprobedFeetHeightMeters (the maximum possible planetary
        // relief envelope + clearance; planetary curvature bends strictly downward from the anchor).
        // When diving from above into the terrain envelope, clamp arrival to safeUnprobedFeetHeightMeters so the next
        // frame engages verified collision coverage before descending into potential mountain relief (#120).
        const bool requireVerifiedCoverage = !startsAboveTerrainEnvelope;
        if (startsAboveTerrainEnvelope && (frame.feetHeightMeters + deltaUpMeters) < safeUnprobedFeetHeightMeters) {
            const float diveFraction = std::clamp((frame.feetHeightMeters - safeUnprobedFeetHeightMeters) / (-deltaUpMeters), 0.0f, 1.0f);
            deltaEastMeters *= diveFraction;
            deltaNorthMeters *= diveFraction;
            deltaUpMeters = safeUnprobedFeetHeightMeters - frame.feetHeightMeters;
        }

        if (requireVerifiedCoverage) {
            const float horizontalCap = (altitudeAboveGround < kNearGroundFinePatchHeightMeters)
                ? kNearGroundFineStepCapMeters
                : kCoarsePatchVerifiedStepCapMeters;
            const float horizontalDistanceMeters = std::hypot(deltaEastMeters, deltaNorthMeters);
            if (horizontalDistanceMeters > horizontalCap) {
                const float scale = horizontalCap / horizontalDistanceMeters;
                deltaEastMeters *= scale;
                deltaNorthMeters *= scale;
            }
        }

        // Block horizontal cliff penetration inside the terrain elevation envelope via multi-scale swept
        // capsule test (fine +/-2 m + coarse +/-16 m max-pooled), testing against the lowest elevation
        // reached during the frame so steep dives cannot clip tall cliffs (#110, #120).
        const float lowestSegmentFeetHeightMeters = std::min(
            frame.feetHeightMeters,
            std::max(frame.feetHeightMeters + deltaUpMeters, frame.groundHeightMeters + kFlyFloorClearanceMeters)
        );
        const float flightCliffHeightMeters =
            (requireVerifiedCoverage ? lowestSegmentFeetHeightMeters : (frame.feetHeightMeters + std::max(0.0f, deltaUpMeters))) +
            kFlyCliffThresholdAboveFeetMeters;
        CapsuleHeightSample finalSolid{};
        if (requireVerifiedCoverage) {
            sweepCapsuleHorizontal(
                probe, frame.startEastMeters, frame.startNorthMeters, deltaEastMeters, deltaNorthMeters, flightCliffHeightMeters, true, finalSolid
            );
        }

        const float destinationEastMeters = frame.startEastMeters + deltaEastMeters;
        const float destinationNorthMeters = frame.startNorthMeters + deltaNorthMeters;
        const CapsuleHeightSample sweptWaveSurface = sampleSweptCapsuleWaveHeightPatch(
            probe,
            frame.startEastMeters,
            frame.startNorthMeters,
            destinationEastMeters,
            destinationNorthMeters,
            kPlayerCapsuleRadiusMeters,
            flightCliffHeightMeters
        );

        float localFloorHeightMeters = predictedFootSurfaceHeightMeters;
        if (finalSolid.hasSample && finalSolid.maxHeightMeters <= flightCliffHeightMeters) {
            localFloorHeightMeters = std::max(localFloorHeightMeters, finalSolid.maxHeightMeters);
        }
        if (sweptWaveSurface.hasSample) {
            localFloorHeightMeters = std::max(localFloorHeightMeters, sweptWaveSurface.maxHeightMeters);
        }
        const float minimumFlightFeetHeightMeters = localFloorHeightMeters + kFlyFloorClearanceMeters;
        if (frame.feetHeightMeters + deltaUpMeters < minimumFlightFeetHeightMeters) {
            deltaUpMeters = minimumFlightFeetHeightMeters - frame.feetHeightMeters;
        }

        world::moveSurfaceCameraAndReanchor(worldState, deltaEastMeters, deltaNorthMeters, deltaUpMeters);
        cameraState.surfaceYawRadians = reprojectYawAfterAnchorTransport(
            cameraState.surfaceYawRadians,
            frame.previousEastAxis,
            frame.previousNorthAxis,
            worldState.surfaceAnchor.eastAxis,
            worldState.surfaceAnchor.northAxis
        );
    } else {
        const CapsuleHeightSample hoverSurface = sampleCapsuleSurfacePatch(
            probe, frame.startEastMeters, frame.startNorthMeters, kPlayerCapsuleRadiusMeters
        );
        float hoverFloorHeightMeters = predictedFootSurfaceHeightMeters;
        if (hoverSurface.hasSample) {
            const float hoverCliffHeightMeters = frame.feetHeightMeters + kFlyCliffThresholdAboveFeetMeters;
            bool useHoverSurfaceHeight = (hoverSurface.maxHeightMeters <= hoverCliffHeightMeters);
            if (!useHoverSurfaceHeight) {
                const CapsuleHeightSample hoverSolid = sampleCapsuleSolidPatch(
                    probe, frame.startEastMeters, frame.startNorthMeters, kPlayerCapsuleRadiusMeters, hoverCliffHeightMeters
                );
                const float hoverSolidHeight = hoverSolid.hasSample ? hoverSolid.maxHeightMeters : -1.0e9f;
                useHoverSurfaceHeight =
                    (hoverSurface.maxHeightMeters > hoverSolidHeight + kLiquidSurfaceSeparationThresholdMeters);
            }
            if (useHoverSurfaceHeight) {
                hoverFloorHeightMeters = std::max(hoverFloorHeightMeters, hoverSurface.maxHeightMeters);
            }
        }
        if (frame.feetHeightMeters < hoverFloorHeightMeters + kFlyFloorClearanceMeters) {
            cameraState.surfacePositionMeters.y = hoverFloorHeightMeters + kFlyFloorClearanceMeters + frame.eyeHeightMeters;
        }
    }
}

} // namespace derivean::engine::player
