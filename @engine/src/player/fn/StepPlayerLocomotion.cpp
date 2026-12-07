// Cohesive 1:1 original DeRivean Walk/Jump/Gravity/Buoyancy-Swim, multi-scale swept fine (+/-2 m) & coarse (+/-16 m) capsule collision, derived-envelope Fly, Z-zoom, and strict click-ray-dispatched Shift+Click teleport controller (721 lines).
#include "player/fn/StepPlayerLocomotion.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

namespace {

constexpr float kFloatDepthMeters = 1.0f;
constexpr float kFloatRangeMeters = 0.4f;
constexpr float kMaxBuoyancyLift = 1.6f;
constexpr float kSwimVerticalSpeedMetersPerSecond = 3.1f;
constexpr float kSwimSprintVerticalSpeedMetersPerSecond = 4.4f;
constexpr float kFlyFloorClearanceMeters = 0.18f;
constexpr float kFlyCliffThresholdAboveFeetMeters = 0.50f;
constexpr float kSweepMaxSubstepMeters = 0.05f;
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

struct CapsuleSolidSample {
    bool hasSample = false;
    bool isFullyCovered = false;
    float maxSolidHeightMeters = -1.0e9f;
    float maxCliffPenetrationMeters = 0.0f;
};

float reprojectYawAfterAnchorTransport(
    float yawRadians,
    const simulation::math::Vector3Double& previousEast,
    const simulation::math::Vector3Double& previousNorth,
    const simulation::math::Vector3Double& nextEast,
    const simulation::math::Vector3Double& nextNorth
) noexcept {
    const double sinYaw = std::sin(static_cast<double>(yawRadians));
    const double cosYaw = std::cos(static_cast<double>(yawRadians));
    const auto worldForward = simulation::math::addVectors(
        simulation::math::scaleVector(previousEast, sinYaw),
        simulation::math::scaleVector(previousNorth, cosYaw)
    );
    const double nextE = simulation::math::computeDotProduct(worldForward, nextEast);
    const double nextN = simulation::math::computeDotProduct(worldForward, nextNorth);
    if (std::hypot(nextE, nextN) < 1.0e-5) {
        return yawRadians;
    }
    return static_cast<float>(std::atan2(nextE, nextN));
}

float resolveLocalGroundHeightMeters(const world::SimulationWorldState& worldState) noexcept {
    const auto& probe = worldState.latestSurfaceProbeResult;
    const float probeFootH = probe.playerFootSurfaceHeightMeters;
    if (std::isfinite(probeFootH)) {
        return probeFootH;
    }
    const auto sample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    return static_cast<float>(sample.surfaceElevationOffsetMeters);
}

// Exact circular capsule vs voxel-column AABB overlap test over a single 32x32 GPU solid-height patch.
CapsuleSolidSample sampleSingleSolidPatchGrid(
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& grid,
    float spacingMeters,
    float patchCenterEastMeters,
    float patchCenterNorthMeters,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingThresholdY
) noexcept {
    CapsuleSolidSample out{};
    constexpr int kDim = static_cast<int>(gpu::kGpuSurfaceProbePatchDimension);
    const float halfSpan = 0.5f * static_cast<float>(kDim) * spacingMeters;

    const float relE = centerEastMeters - patchCenterEastMeters;
    const float relN = centerNorthMeters - patchCenterNorthMeters;
    if (std::abs(relE) > halfSpan + capsuleRadiusMeters ||
        std::abs(relN) > halfSpan + capsuleRadiusMeters) {
        return out;
    }
    out.isFullyCovered =
        (std::abs(relE) + capsuleRadiusMeters <= halfSpan) &&
        (std::abs(relN) + capsuleRadiusMeters <= halfSpan);

    const int peMin = std::clamp(static_cast<int>(std::floor((relE - capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int peMax = std::clamp(static_cast<int>(std::floor((relE + capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int pnMin = std::clamp(static_cast<int>(std::floor((relN - capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int pnMax = std::clamp(static_cast<int>(std::floor((relN + capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const float radiusSq = capsuleRadiusMeters * capsuleRadiusMeters;

    for (int pn = pnMin; pn <= pnMax; ++pn) {
        const float minN = static_cast<float>(pn) * spacingMeters - halfSpan;
        const float maxN = minN + spacingMeters;
        const float dN = std::max({minN - relN, relN - maxN, 0.0f});
        const float dNSq = dN * dN;
        if (dNSq >= radiusSq) {
            continue;
        }
        const std::size_t rowBase = static_cast<std::size_t>(pn) * static_cast<std::size_t>(kDim);
        for (int pe = peMin; pe <= peMax; ++pe) {
            const float minE = static_cast<float>(pe) * spacingMeters - halfSpan;
            const float maxE = minE + spacingMeters;
            const float dE = std::max({minE - relE, relE - maxE, 0.0f});
            const float distSq = dE * dE + dNSq;
            if (distSq < radiusSq) {
                const float cellH = grid[rowBase + static_cast<std::size_t>(pe)];
                if (!std::isfinite(cellH)) {
                    continue;
                }
                out.hasSample = true;
                out.maxSolidHeightMeters = std::max(out.maxSolidHeightMeters, cellH);
                if (cellH > blockingThresholdY) {
                    const float pen = capsuleRadiusMeters - std::sqrt(distSq);
                    out.maxCliffPenetrationMeters = std::max(out.maxCliffPenetrationMeters, pen);
                }
            }
        }
    }
    return out;
}

// Multi-scale GPU collision lookup: fine (+/-2.0 m, 0.125 m) when fully covered, else coarse (+/-16.0 m, 1.0 m max-pooled, #110).
CapsuleSolidSample sampleCapsuleSolidPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingThresholdY
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        return CapsuleSolidSample{};
    }
    const CapsuleSolidSample fine = sampleSingleSolidPatchGrid(
        probe.localSolidHeightPatch,
        gpu::kGpuSurfaceProbePatchSpacingMeters,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingThresholdY
    );
    if (fine.isFullyCovered) {
        return fine;
    }
    CapsuleSolidSample coarse = sampleSingleSolidPatchGrid(
        probe.coarseSolidHeightPatch,
        gpu::kGpuSurfaceProbeCoarsePatchSpacingMeters,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingThresholdY
    );
    if (fine.hasSample) {
        coarse.hasSample = true;
        coarse.maxSolidHeightMeters = std::max(coarse.maxSolidHeightMeters, fine.maxSolidHeightMeters);
        coarse.maxCliffPenetrationMeters = std::max(coarse.maxCliffPenetrationMeters, fine.maxCliffPenetrationMeters);
    }
    return coarse;
}

bool isCandidateBlockedByCliff(
    const gpu::GpuSurfaceProbeResult& probe,
    float currentEast,
    float currentNorth,
    float candidateEast,
    float candidateNorth,
    float capsuleRadiusMeters,
    float blockingThresholdY,
    bool requireVerifiedCoverage
) noexcept {
    const CapsuleSolidSample cand =
        sampleCapsuleSolidPatch(probe, candidateEast, candidateNorth, capsuleRadiusMeters, blockingThresholdY);
    if (requireVerifiedCoverage && !cand.isFullyCovered) {
        // Never allow moving blindly beyond verified collision patch coverage (#110 follow-up Finding 1).
        // Permit only moving strictly back toward the patch center if starting outside coverage.
        const float curDist = std::hypot(currentEast - probe.patchCenterEastMeters, currentNorth - probe.patchCenterNorthMeters);
        const float candDist = std::hypot(candidateEast - probe.patchCenterEastMeters, candidateNorth - probe.patchCenterNorthMeters);
        if (candDist >= curDist - 1.0e-4f) {
            return true;
        }
    }
    if (!cand.hasSample || cand.maxCliffPenetrationMeters <= 0.0f) {
        return false;
    }
    const CapsuleSolidSample cur =
        sampleCapsuleSolidPatch(probe, currentEast, currentNorth, capsuleRadiusMeters, blockingThresholdY);
    // Allow moving strictly away from a cliff if already slightly overlapping its perimeter halo.
    if (cur.hasSample && cur.maxCliffPenetrationMeters > 0.0f &&
        cand.maxCliffPenetrationMeters < cur.maxCliffPenetrationMeters - 1.0e-4f) {
        return false;
    }
    return true;
}

// Sub-stepped swept circular capsule horizontal move with smooth axis wall-sliding (#110).
void sweepCapsuleHorizontal(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEast,
    float startNorth,
    float& inOutDeltaEast,
    float& inOutDeltaNorth,
    float blockingThresholdY,
    bool requireVerifiedCoverage,
    CapsuleSolidSample& outFinalSample
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        // Fallback for synthetic CPU tests without a GPU 32x32 patch.
        if (inOutDeltaEast > 0.0f && probe.footEastSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaEast = 0.0f;
        } else if (inOutDeltaEast < 0.0f && probe.footWestSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaEast = 0.0f;
        }
        if (inOutDeltaNorth > 0.0f && probe.footNorthSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaNorth = 0.0f;
        } else if (inOutDeltaNorth < 0.0f && probe.footSouthSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaNorth = 0.0f;
        }
        outFinalSample = CapsuleSolidSample{};
        return;
    }

    const float totalDist = std::hypot(inOutDeltaEast, inOutDeltaNorth);
    const int substeps = (totalDist > 1.0e-5f)
        ? std::clamp(static_cast<int>(std::ceil(totalDist / kSweepMaxSubstepMeters)), 1, 256)
        : 1;
    const float stepE = inOutDeltaEast / static_cast<float>(substeps);
    const float stepN = inOutDeltaNorth / static_cast<float>(substeps);

    float curE = startEast;
    float curN = startNorth;
    for (int s = 0; s < substeps; ++s) {
        if (totalDist <= 1.0e-5f) {
            break;
        }
        const float tryE = curE + stepE;
        const float tryN = curN + stepN;
        if (!isCandidateBlockedByCliff(probe, curE, curN, tryE, tryN, kPlayerCapsuleRadiusMeters, blockingThresholdY, requireVerifiedCoverage)) {
            curE = tryE;
            curN = tryN;
            continue;
        }
        bool slid = false;
        if (std::abs(stepE) > 1.0e-6f &&
            !isCandidateBlockedByCliff(probe, curE, curN, tryE, curN, kPlayerCapsuleRadiusMeters, blockingThresholdY, requireVerifiedCoverage)) {
            curE = tryE;
            slid = true;
        }
        if (std::abs(stepN) > 1.0e-6f &&
            !isCandidateBlockedByCliff(probe, curE, curN, curE, tryN, kPlayerCapsuleRadiusMeters, blockingThresholdY, requireVerifiedCoverage)) {
            curN = tryN;
            slid = true;
        }
        if (!slid) {
            break;
        }
    }

    inOutDeltaEast = curE - startEast;
    inOutDeltaNorth = curN - startNorth;
    outFinalSample = sampleCapsuleSolidPatch(probe, curE, curN, kPlayerCapsuleRadiusMeters, blockingThresholdY);
}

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

void stepPlayerLocomotion(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    double frameDeltaSeconds
) {
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels) {
        return;
    }

    const float dt = static_cast<float>(std::clamp(frameDeltaSeconds, 0.0005, 0.05));
    auto& cam = worldState.cameraState;
    auto& loco = worldState.playerLocomotion;
    const auto& probe = worldState.latestSurfaceProbeResult;

    // Smooth telescope zoom (Z hold: 16 deg vs 62 deg default).
    const float targetFov = command.zoomHeld ? kPlayerZoomFovRadians : kPlayerDefaultFovRadians;
    const float fovBlend = std::min(1.0f, dt * 14.0f);
    loco.currentFieldOfViewRadians += (targetFov - loco.currentFieldOfViewRadians) * fovBlend;
    cam.verticalFieldOfViewRadians = loco.currentFieldOfViewRadians;

    const glm::vec3 lookDir = camera::computeSurfaceForwardDirection(cam);
    const glm::vec3 flatLook = glm::normalize(glm::vec3{lookDir.x, 0.0f, lookDir.z});
    const glm::vec3 rightDir = glm::normalize(glm::cross(flatLook, glm::vec3{0.0f, 1.0f, 0.0f}));

    const float eyeHeight = cam.eyeHeightAboveSurfaceMeters;
    const float groundY = resolveLocalGroundHeightMeters(worldState);
    const float startEast = cam.surfacePositionMeters.x;
    const float startNorth = -cam.surfacePositionMeters.z;
    float feetY = cam.surfacePositionMeters.y - eyeHeight;

    const auto previousEastAxis = worldState.surfaceAnchor.eastAxis;
    const auto previousNorthAxis = worldState.surfaceAnchor.northAxis;

    if (!cam.isWalkModeEnabled) {
        // Original DeRivean 3D flight with swept capsule cliff collision & local floor clearance (#110).
        loco.verticalVelocityMetersPerSecond = 0.0f;
        loco.isGrounded = false;

        glm::vec3 thrust{0.0f, command.ascendInput, 0.0f};
        thrust += lookDir * command.forwardInput;
        thrust += rightDir * command.rightInput;
        const float thrustLen = glm::length(thrust);

        const float altitudeAboveGround = std::max(0.0f, feetY - groundY);
        const float safeUnprobedFeetY = computeSafeUnprobedFlightFeetElevationMeters(worldState, groundY);
        const float orbitalFlightFeetY = std::max(
            safeUnprobedFeetY,
            static_cast<float>(gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters)
        );
        const bool startsAboveTerrainEnvelope = (feetY > safeUnprobedFeetY);

        const float cruiseBase = std::max(kPlayerFlySpeedMetersPerSecond, cam.surfaceMoveSpeedMetersPerSecond);
        float speed = cruiseBase;
        if (command.boostHeld) {
            const float altitudeScale = 1.0f + altitudeAboveGround / 1000.0f;
            speed = std::max(
                kPlayerBoostFlySpeedMetersPerSecond * std::min(altitudeScale, 60.0f),
                altitudeAboveGround * 0.90f
            );
        } else if (altitudeAboveGround > 250.0f) {
            speed = std::max(cruiseBase, altitudeAboveGround * 0.45f);
        }

        if (thrustLen > 1.0e-4f) {
            const glm::vec3 normalizedThrust = thrust / std::max(1.0f, thrustLen);
            float perFrameStepCap = kTerrainEnvelopeVerticalStepCapMeters;
            if (startsAboveTerrainEnvelope) {
                perFrameStepCap = (feetY > orbitalFlightFeetY)
                    ? kOrbitalFlightStepCapMeters
                    : kHighAltitudeLocalDomainStepCapMeters;
            } else if (altitudeAboveGround < kNearGroundFinePatchHeightMeters) {
                perFrameStepCap = kNearGroundFineStepCapMeters;
            }
            glm::vec3 displacement = normalizedThrust * std::min(speed * dt, perFrameStepCap);
            float deltaEast = displacement.x;
            float deltaNorth = -displacement.z;
            float deltaUp = displacement.y;

            // Leaving verified collision coverage is provably safe ONLY when the entire frame segment
            // [feetY, feetY + deltaUp] stays strictly above safeUnprobedFeetY (the maximum possible planetary
            // relief envelope + clearance; planetary curvature bends strictly downward from the anchor).
            // When diving from above into the terrain envelope, clamp arrival to safeUnprobedFeetY so the next
            // frame engages verified collision coverage before descending into potential mountain relief (#120).
            const bool requireVerifiedCoverage = !startsAboveTerrainEnvelope;
            if (startsAboveTerrainEnvelope && (feetY + deltaUp) < safeUnprobedFeetY) {
                const float diveFraction = std::clamp((feetY - safeUnprobedFeetY) / (-deltaUp), 0.0f, 1.0f);
                deltaEast *= diveFraction;
                deltaNorth *= diveFraction;
                deltaUp = safeUnprobedFeetY - feetY;
            }

            if (requireVerifiedCoverage) {
                const float horizontalCap = (altitudeAboveGround < kNearGroundFinePatchHeightMeters)
                    ? kNearGroundFineStepCapMeters
                    : kCoarsePatchVerifiedStepCapMeters;
                const float horizontalDist = std::hypot(deltaEast, deltaNorth);
                if (horizontalDist > horizontalCap) {
                    const float scale = horizontalCap / horizontalDist;
                    deltaEast *= scale;
                    deltaNorth *= scale;
                }
            }

            // Block horizontal cliff penetration inside the terrain elevation envelope via multi-scale swept
            // capsule test (fine +/-2 m + coarse +/-16 m max-pooled), testing against the lowest elevation
            // reached during the frame so steep dives cannot clip tall cliffs (#110, #120).
            const float lowestSegmentFeetY = std::min(
                feetY,
                std::max(feetY + deltaUp, groundY + kFlyFloorClearanceMeters)
            );
            const float flyCliffThresholdY =
                (requireVerifiedCoverage ? lowestSegmentFeetY : (feetY + std::max(0.0f, deltaUp))) +
                kFlyCliffThresholdAboveFeetMeters;
            CapsuleSolidSample finalSolid{};
            if (requireVerifiedCoverage) {
                sweepCapsuleHorizontal(
                    probe, startEast, startNorth, deltaEast, deltaNorth, flyCliffThresholdY, true, finalSolid
                );
            }

            float localFloorY = groundY;
            if (finalSolid.hasSample && finalSolid.maxSolidHeightMeters <= flyCliffThresholdY) {
                localFloorY = std::max(localFloorY, finalSolid.maxSolidHeightMeters);
            }
            const float minimumFlyFeetY = localFloorY + kFlyFloorClearanceMeters;
            if (feetY + deltaUp < minimumFlyFeetY) {
                deltaUp = minimumFlyFeetY - feetY;
            }

            world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, deltaUp);
            cam.surfaceYawRadians = reprojectYawAfterAnchorTransport(
                cam.surfaceYawRadians,
                previousEastAxis,
                previousNorthAxis,
                worldState.surfaceAnchor.eastAxis,
                worldState.surfaceAnchor.northAxis
            );
        } else if (feetY < groundY + kFlyFloorClearanceMeters) {
            cam.surfacePositionMeters.y = groundY + kFlyFloorClearanceMeters + eyeHeight;
        }
        return;
    }

    // Walk & Swim Mode: authoritative gravity, Archimedes buoyancy + 3D swimming/diving in mobile liquids,
    // Space jumping, 0.28 m step-up & floor-stick, and swept 32x32 circular capsule cliff collision (#110).
    const float gravity = static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
    const bool onMobileLiquid = (probe.footSolidFraction < 0.60f);
    float mobileFluidDepth = probe.footMobileFluidDepthMeters;
    if (mobileFluidDepth <= 0.05f && onMobileLiquid && probe.patchValidFlag < 0.5f) {
        mobileFluidDepth = (probe.fluidDepthMeters > 0.05f) ? probe.fluidDepthMeters : 4.0f;
    }
    const bool inLiquidColumn = onMobileLiquid && (mobileFluidDepth > 0.05f) && (feetY <= groundY + 0.08f);
    const float submergeDepth = inLiquidColumn ? std::max(0.0f, groundY - feetY) : 0.0f;
    const float liquidDrag = inLiquidColumn
        ? std::max(0.45f, 1.0f - 0.45f * std::min(submergeDepth, 1.4f))
        : (onMobileLiquid ? 0.62f : 1.0f);

    float moveSpeed = command.sprintHeld ? kPlayerSprintSpeedMetersPerSecond : kPlayerWalkSpeedMetersPerSecond;
    if (command.boostHeld) {
        moveSpeed *= kPlayerFootBoostMultiplier;
    }
    moveSpeed *= liquidDrag;

    glm::vec3 wishHorizontal = flatLook * command.forwardInput + rightDir * command.rightInput;
    const float wishLen = glm::length(wishHorizontal);
    if (wishLen > 1.0f) {
        wishHorizontal /= wishLen;
    }
    float velEast = wishHorizontal.x * moveSpeed;
    float velNorth = -wishHorizontal.z * moveSpeed;

    // Couple live GPU surface current drift when wading or swimming in mobile liquid.
    if (inLiquidColumn || (onMobileLiquid && loco.isGrounded)) {
        velEast += std::clamp(probe.footFlowVelocityEastMetersPerSecond * 0.55f, -3.5f, 3.5f);
        velNorth += std::clamp(probe.footFlowVelocityNorthMetersPerSecond * 0.55f, -3.5f, 3.5f);
    }

    float deltaEast = velEast * dt;
    float deltaNorth = velNorth * dt;
    const float maxClimbableY = feetY + kPlayerStepUpHeightMeters;
    CapsuleSolidSample finalSolid{};
    sweepCapsuleHorizontal(probe, startEast, startNorth, deltaEast, deltaNorth, maxClimbableY, true, finalSolid);

    float newFeetY = feetY;
    if (inLiquidColumn) {
        // 1:1 original DeRivean fluid buoyancy & 3D swimming/diving (Player.cpp:182-237):
        // liquid surface is NOT a solid floor; solid clamping occurs only at the seabed below the fluid column.
        const float seabedY = std::max(
            groundY - mobileFluidDepth,
            (finalSolid.hasSample && finalSolid.maxSolidHeightMeters <= maxClimbableY)
                ? finalSolid.maxSolidHeightMeters
                : (groundY - mobileFluidDepth)
        );
        const float buoyancyLift =
            std::clamp((submergeDepth - kFloatDepthMeters) / kFloatRangeMeters, 0.0f, kMaxBuoyancyLift);
        const float pitchSwim = (command.forwardInput > 0.15f) ? (command.forwardInput * lookDir.y) : 0.0f;
        const float vertInput = std::clamp(command.ascendInput + pitchSwim * 1.15f, -1.0f, 1.0f);

        if (command.jumpPressed && submergeDepth < 0.35f) {
            loco.verticalVelocityMetersPerSecond =
                std::max(kPlayerSwimStrokeSpeedMetersPerSecond, kPlayerJumpSpeedMetersPerSecond * 0.85f);
        } else if (std::abs(vertInput) > 0.05f) {
            const float targetSwimVy =
                vertInput * (command.sprintHeld ? kSwimSprintVerticalSpeedMetersPerSecond : kSwimVerticalSpeedMetersPerSecond);
            loco.verticalVelocityMetersPerSecond +=
                (targetSwimVy - loco.verticalVelocityMetersPerSecond) * std::min(1.0f, dt * 8.0f);
        } else {
            const float netBuoyancyAccel = (buoyancyLift - 1.0f) * gravity - 3.5f * loco.verticalVelocityMetersPerSecond;
            loco.verticalVelocityMetersPerSecond =
                std::clamp(loco.verticalVelocityMetersPerSecond + netBuoyancyAccel * dt, -12.0f, 12.0f);
        }

        newFeetY = feetY + loco.verticalVelocityMetersPerSecond * dt;
        if (newFeetY <= seabedY) {
            newFeetY = seabedY;
            loco.verticalVelocityMetersPerSecond = std::max(0.0f, loco.verticalVelocityMetersPerSecond);
            loco.isGrounded = true;
        } else {
            loco.isGrounded = false;
        }
    } else {
        // Solid-ground Walk/Jump/Gravity/Step-up.
        float effectiveSolidGroundY = groundY;
        if (finalSolid.hasSample && finalSolid.maxSolidHeightMeters <= maxClimbableY) {
            effectiveSolidGroundY = std::max(effectiveSolidGroundY, finalSolid.maxSolidHeightMeters);
        }

        const bool wasGrounded =
            loco.isGrounded || (feetY <= effectiveSolidGroundY + 0.08f && loco.verticalVelocityMetersPerSecond <= 0.15f);

        bool jumpedThisFrame = false;
        if (command.jumpPressed && wasGrounded) {
            loco.verticalVelocityMetersPerSecond = kPlayerJumpSpeedMetersPerSecond;
            loco.isGrounded = false;
            jumpedThisFrame = true;
        }

        if (!jumpedThisFrame && wasGrounded && std::abs(effectiveSolidGroundY - feetY) <= kPlayerStickToFloorStepDownMeters) {
            newFeetY = effectiveSolidGroundY;
            loco.verticalVelocityMetersPerSecond = 0.0f;
            loco.isGrounded = true;
        } else {
            loco.verticalVelocityMetersPerSecond =
                std::max(loco.verticalVelocityMetersPerSecond - gravity * dt, -65.0f);
            newFeetY = feetY + loco.verticalVelocityMetersPerSecond * dt;
            if (newFeetY <= effectiveSolidGroundY) {
                newFeetY = effectiveSolidGroundY;
                loco.verticalVelocityMetersPerSecond = 0.0f;
                loco.isGrounded = true;
            } else {
                loco.isGrounded = false;
            }
        }
    }

    if (std::abs(deltaEast) > 0.0f || std::abs(deltaNorth) > 0.0f) {
        world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, 0.0f);
        cam.surfaceYawRadians = reprojectYawAfterAnchorTransport(
            cam.surfaceYawRadians,
            previousEastAxis,
            previousNorthAxis,
            worldState.surfaceAnchor.eastAxis,
            worldState.surfaceAnchor.northAxis
        );
    }
    cam.surfacePositionMeters.y = newFeetY + eyeHeight;
}

namespace {

bool doesProbeMatchTeleportRay(
    const gpu::GpuSurfaceProbeResult& probe,
    const glm::vec3& expectedOrigin,
    const glm::vec3& expectedDir,
    std::uint64_t expectedAnchorGen
) noexcept {
    if (!probe.hasRayMetadata) {
        return true; // Synthetic CPU probe without GPU dispatch metadata.
    }
    const glm::vec3 probeOrigin{probe.probeRayOriginX, probe.probeRayOriginY, probe.probeRayOriginZ};
    const glm::vec3 probeDir{probe.probeRayDirX, probe.probeRayDirY, probe.probeRayDirZ};
    // Strict exact-ray match (<0.08 deg, <=5 cm origin): at 1 km altitude a 4 deg stale ray misses by ~70 m (#110 Finding 2).
    return (probe.probeAnchorGeneration == expectedAnchorGen) &&
           (glm::dot(probeDir, expectedDir) >= 0.999999f) &&
           (glm::length(probeOrigin - expectedOrigin) <= 0.05f);
}

bool executeCrosshairTeleportFromProbe(world::SimulationWorldState& worldState) {
    const auto& probe = worldState.latestSurfaceProbeResult;
    worldState.pendingCrosshairTeleport = false;
    const double currentCameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    const double probeOriginHeightMeters = probe.hasRayMetadata
        ? static_cast<double>(probe.probeRayOriginY)
        : currentCameraHeightMeters;
    if (!gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(currentCameraHeightMeters) ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(probeOriginHeightMeters) ||
        probe.hitFoundFlag < 0.5f) {
        return false;
    }

    const float targetEast = probe.hitEastMeters;
    const float targetNorth = probe.hitNorthMeters;
    const float horizontalDistance = std::hypot(targetEast, targetNorth);
    if (horizontalDistance < 0.25f) {
        return false;
    }

    const float safeLandingFeetY = probe.hitSurfaceHeightMeters + 0.15f;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;

    if (horizontalDistance <= 12000.0f) {
        const float deltaEast = targetEast - worldState.cameraState.surfacePositionMeters.x;
        const float deltaNorth = targetNorth - (-worldState.cameraState.surfacePositionMeters.z);
        world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, 0.0f);
        worldState.cameraState.surfacePositionMeters.y =
            safeLandingFeetY + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    } else {
        const auto targetAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
            worldState.planetGrid,
            worldState.surfaceAnchor,
            static_cast<double>(targetEast),
            static_cast<double>(targetNorth)
        );
        world::landAtPlanetDirection(worldState, targetAnchor.anchorDirection);
    }
    return true;
}

} // namespace

bool teleportPlayerToCrosshairTarget(world::SimulationWorldState& worldState) {
    const double cameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(cameraHeightMeters)) {
        worldState.pendingCrosshairTeleport = false;
        return false;
    }
    const auto& probe = worldState.latestSurfaceProbeResult;
    const glm::vec3 curOrigin = worldState.cameraState.surfacePositionMeters;
    const glm::vec3 curDir = camera::computeSurfaceForwardDirection(worldState.cameraState);

    if (worldState.pendingCrosshairTeleport &&
        worldState.pendingTeleportAnchorGeneration == worldState.surfaceAnchorGeneration &&
        doesProbeMatchTeleportRay(
            probe,
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
            worldState.pendingTeleportAnchorGeneration
        )) {
        return executeCrosshairTeleportFromProbe(worldState);
    }

    if (doesProbeMatchTeleportRay(probe, curOrigin, curDir, worldState.surfaceAnchorGeneration)) {
        return executeCrosshairTeleportFromProbe(worldState);
    }

    // Store the exact clicked ray so resolveSurfaceProbeRayForFrame dispatches it on the very next GPU frame (#110).
    worldState.pendingCrosshairTeleport = true;
    worldState.pendingTeleportRayOriginMeters = curOrigin;
    worldState.pendingTeleportRayDirectionUnit = curDir;
    worldState.pendingTeleportAnchorGeneration = worldState.surfaceAnchorGeneration;
    return false;
}

bool completePendingCrosshairTeleport(world::SimulationWorldState& worldState) {
    if (!worldState.pendingCrosshairTeleport) {
        return false;
    }
    const double currentCameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    const double pendingOriginHeightMeters = static_cast<double>(worldState.pendingTeleportRayOriginMeters.y);
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        worldState.pendingTeleportAnchorGeneration != worldState.surfaceAnchorGeneration ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(currentCameraHeightMeters) ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(pendingOriginHeightMeters)) {
        worldState.pendingCrosshairTeleport = false;
        return false;
    }
    if (!doesProbeMatchTeleportRay(
            worldState.latestSurfaceProbeResult,
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
            worldState.pendingTeleportAnchorGeneration
        )) {
        return false;
    }
    return executeCrosshairTeleportFromProbe(worldState);
}

camera::CameraRay resolveSurfaceProbeRayForFrame(
    const world::SimulationWorldState& worldState,
    float viewportAspectRatio
) noexcept {
    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels &&
        worldState.pendingCrosshairTeleport &&
        worldState.pendingTeleportAnchorGeneration == worldState.surfaceAnchorGeneration) {
        return camera::CameraRay{
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
        };
    }
    return camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState,
        camera::ViewMode::SurfaceVoxels,
        viewportAspectRatio,
        0.5f,
        0.5f
    );
}

} // namespace derivean::engine::player
