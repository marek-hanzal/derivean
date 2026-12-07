// Cohesive world lifecycle, landing transitions, split simulation clock operations, deterministic 1/60 s micro-step accumulator, orbital time-warp queue, relief envelope, and derived horizon crosshair fallback (890 lines).
#include "world/fn/SimulationWorldFunctions.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "threading/type/ThreadQualityOfService.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

namespace {

inline constexpr float orbitalGlobeRenderRadius = 10.0f;

} // namespace

SimulationWorldState createInitialSimulationWorld(std::uint64_t randomSeed) {
    SimulationWorldState worldState{};
    worldState.planetConfiguration.randomSeed = randomSeed;
    worldState.performanceThreadPool = std::make_unique<threading::NativeThreadPool>(
        threading::ThreadQualityOfService::PerformanceCore
    );
    worldState.efficiencyThreadPool = std::make_unique<threading::NativeThreadPool>(
        threading::ThreadQualityOfService::EfficiencyCore
    );

    worldState.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
        worldState.planetConfiguration.targetCellSpacingKilometers,
        worldState.planetConfiguration.planetRadiusMeters,
        worldState.planetConfiguration.lloydRelaxationIterations
    );
    worldState.initialPlanetState = simulation::planet::initializePlanetState(
        worldState.planetGrid,
        worldState.planetConfiguration
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.lastSynchronizedPlanetClock = simulation::time::SimulationClock{};
    worldState.lastSyncedPlanetTimeSeconds = 0.0;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );

    // Consciously preserve the canonical physical default spawn site (14 deg N, 22 deg W in East-positive ECEF).
    const simulation::math::Vector3Double initialLandingDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(14.0, -22.0);
    worldState.surfaceAnchor = voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, initialLandingDirection);
    const auto initialLandingSample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState, initialLandingDirection
    );
    worldState.pendingSurfaceTransition = SurfaceLandingTransition{};
    worldState.cameraState.surfacePositionMeters = glm::vec3{
        0.0f,
        static_cast<float>(initialLandingSample.surfaceElevationOffsetMeters) +
            worldState.cameraState.eyeHeightAboveSurfaceMeters,
        0.0f,
    };
    worldState.requiresGpuPlanetReset = true;
    worldState.requiresGpuSurfaceReset = true;
    return worldState;
}

void resetSimulationWorld(SimulationWorldState& worldState) {
    worldState.initialPlanetState = simulation::planet::initializePlanetState(
        worldState.planetGrid,
        worldState.planetConfiguration
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.lastSynchronizedPlanetClock = simulation::time::SimulationClock{};
    worldState.lastSyncedPlanetTimeSeconds = 0.0;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );
    worldState.elapsedSimulationClock = simulation::time::SimulationClock{};
    worldState.elapsedSimulationSeconds = 0.0;
    worldState.completedSimulationSteps = 0ULL;
    worldState.pendingSingleStepCount = 0U;
    worldState.pendingRadiativeTimeJumpSeconds = 0.0;
    worldState.microStepAccumulatorSeconds = 0.0;
    worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
    worldState.pendingOrbitalWarpSeconds = 0.0;
    worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
    worldState.isPendingOrbitalWarpGeological = false;
    worldState.orbitalMacroEpoch = 0ULL;
    worldState.activeSurfaceBufferMacroEpoch = 0ULL;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    worldState.pendingSurfaceTransition = SurfaceLandingTransition{};
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = false;
    worldState.playerLocomotion.isIntentionallySubmerged = false;
    worldState.requiresGpuPlanetReset = true;
    worldState.requiresGpuSurfaceReset = true;
}

void landAtPlanetDirection(
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& unitDirection
) {
    const simulation::math::Vector3Double normalizedTarget = simulation::math::normalizeVector(unitDirection);
    const voxel::SurfaceAnchor previousAnchor =
        worldState.pendingSurfaceTransition.pendingRegionSwitch
            ? worldState.pendingSurfaceTransition.previousAnchor
            : worldState.surfaceAnchor;
    const double cosineAngle = std::clamp(
        simulation::math::computeDotProduct(previousAnchor.anchorDirection, normalizedTarget),
        -1.0,
        1.0
    );
    const double greatCircleMeters =
        std::acos(cosineAngle) * worldState.planetConfiguration.planetRadiusMeters;

    // Case 1: Re-landing at the same committed spot preserves live evolved GPU surface state untouched
    // ONLY if the active GPU surface buffer matches the current orbital macro epoch (#87).
    // If orbital time-warp advanced the planet while in orbit, force a fresh surface rebuild before entering SurfaceVoxels.
    const bool activeSurfaceStale =
        (worldState.activeSurfaceBufferMacroEpoch != worldState.orbitalMacroEpoch);
    if (greatCircleMeters < 1.0 && !worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        if (activeSurfaceStale) {
            worldState.pendingSurfaceTransition.previousAnchor = previousAnchor;
            worldState.pendingSurfaceTransition.targetAnchor = previousAnchor;
            worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
            worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
            worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
            worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
            return;
        }
        worldState.cameraState.surfacePitchRadians = -0.14f;
        worldState.cameraState.surfacePositionMeters = glm::vec3{
            0.0f,
            worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters +
                worldState.cameraState.eyeHeightAboveSurfaceMeters,
            0.0f,
        };
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = true;
        if (!worldState.pendingSurfaceTransition.isReplayInProgress) {
            worldState.activeViewMode = camera::ViewMode::SurfaceVoxels;
        }
        return;
    }

    // Case 2: Any new planetary landing (nearby or distant) goes through the region transition manager so
    // the departing site's live fine detail is ALWAYS cached before shifting or switching, and any catch-up
    // replay is budgeted across frames before publishing SurfaceVoxels.
    // Keep worldState.surfaceAnchor, surfaceAnchorGeneration, and cameraState untouched until
    // preparePendingSurfaceTransition confirms GPU upload/init/shift success (#111 P1).
    const simulation::math::Vector3Double tangentDisplacement = simulation::math::subtractVectors(
        normalizedTarget,
        simulation::math::scaleVector(previousAnchor.anchorDirection, cosineAngle)
    );
    const double tangentLength = simulation::math::computeVectorLength(tangentDisplacement);
    double deltaEastMeters = 0.0;
    double deltaNorthMeters = 0.0;
    if (tangentLength > 1.0e-12) {
        const simulation::math::Vector3Double unitGeodesicTangent =
            simulation::math::scaleVector(tangentDisplacement, 1.0 / tangentLength);
        deltaEastMeters =
            simulation::math::computeDotProduct(unitGeodesicTangent, previousAnchor.eastAxis) * greatCircleMeters;
        deltaNorthMeters =
            simulation::math::computeDotProduct(unitGeodesicTangent, previousAnchor.northAxis) * greatCircleMeters;
    }
    constexpr double liveShiftRadiusMeters = 12000.0;
    const bool isNearbyFootprintShift =
        greatCircleMeters < liveShiftRadiusMeters &&
        std::abs(deltaEastMeters) < liveShiftRadiusMeters &&
        std::abs(deltaNorthMeters) < liveShiftRadiusMeters;

    const voxel::SurfaceAnchor targetAnchor = isNearbyFootprintShift
        ? voxel::transportSurfaceAnchorToDirection(worldState.planetGrid, previousAnchor, normalizedTarget)
        : voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, normalizedTarget);
    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        worldState.pendingSurfaceTransition.previousAnchor = previousAnchor;
    }
    worldState.pendingSurfaceTransition.targetAnchor = targetAnchor;
    worldState.pendingSurfaceTransition.isNearbyFootprintShift = isNearbyFootprintShift;
    worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = isNearbyFootprintShift ? deltaEastMeters : 0.0;
    worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = isNearbyFootprintShift ? deltaNorthMeters : 0.0;
    worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
}

void switchActiveViewMode(SimulationWorldState& worldState, camera::ViewMode targetViewMode) {
    if (targetViewMode != camera::ViewMode::OrbitalGlobe) {
        // Macro deep-time warp runs strictly in OrbitalGlobe view.
        worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
        worldState.pendingOrbitalWarpSeconds = 0.0;
        worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
        worldState.isPendingOrbitalWarpGeological = false;
    }
    if (targetViewMode == camera::ViewMode::SurfaceVoxels &&
        worldState.activeSurfaceBufferMacroEpoch != worldState.orbitalMacroEpoch) {
        // Keep OrbitalGlobe visible until preparePendingSurfaceTransition rebuilds the active surface buffer
        // from the evolved authoritative GPU planet (#87).
        if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
            worldState.pendingSurfaceTransition.previousAnchor = worldState.surfaceAnchor;
            worldState.pendingSurfaceTransition.targetAnchor = worldState.surfaceAnchor;
            worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
            worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
            worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
            worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
        }
        return;
    }
    worldState.activeViewMode = targetViewMode;
}

void queueOrbitalTimeWarpDuration(SimulationWorldState& worldState, double durationSeconds) noexcept {
    if (durationSeconds <= 0.0) {
        return;
    }
    worldState.activeViewMode = camera::ViewMode::OrbitalGlobe;
    if (simulation::astronomy::isGeologicalWarpDurationSeconds(durationSeconds)) {
        worldState.isPendingOrbitalWarpGeological = true;
    }
    worldState.pendingOrbitalWarpSeconds += durationSeconds;
}

void setOrbitalWarpRate(SimulationWorldState& worldState, double rateSecondsPerRealSecond) noexcept {
    const double clampedRate = std::max(0.0, rateSecondsPerRealSecond);
    worldState.orbitalWarpRateSecondsPerRealSecond = clampedRate;
    if (clampedRate > 0.0) {
        worldState.activeViewMode = camera::ViewMode::OrbitalGlobe;
        worldState.isSimulationPaused = false;
        if (worldState.pendingOrbitalWarpSeconds <= 1.0e-9) {
            worldState.isPendingOrbitalWarpGeological = false;
        } else if (simulation::astronomy::isGeologicalWarpDurationSeconds(clampedRate)) {
            worldState.isPendingOrbitalWarpGeological = true;
        }
    } else {
        // Returning explicitly to live 1x clears queued warp work and held sub-quantum credit (#97).
        worldState.pendingOrbitalWarpSeconds = 0.0;
        worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
        worldState.isPendingOrbitalWarpGeological = false;
    }
}

double computeReadyOrbitalWarpStepSeconds(
    const SimulationWorldState& worldState,
    double pendingWarpSeconds,
    double pendingContinuousWarpSeconds,
    bool isPendingWarpGeological
) noexcept {
    const auto& configuration = worldState.planetConfiguration.astronomyConfiguration;
    const auto clock = readWorldSimulationClock(worldState);
    const double warpRate = worldState.orbitalWarpRateSecondsPerRealSecond;
    if (worldState.isSimulationPaused && pendingContinuousWarpSeconds > 0.0 &&
        simulation::astronomy::computeCanonicalOrbitalWarpStepQuantumSeconds(
            configuration, clock, pendingContinuousWarpSeconds, warpRate, isPendingWarpGeological
        ) > 0.0) {
        // A whole continuous quantum is paused work. A held fraction may still complete an explicit jump (#97).
        pendingWarpSeconds -= pendingContinuousWarpSeconds;
    }
    return simulation::astronomy::computeCanonicalOrbitalWarpStepQuantumSeconds(
        configuration, clock, pendingWarpSeconds, warpRate, isPendingWarpGeological
    );
}

bool hasActiveOrbitalTimeWarpWork(const SimulationWorldState& worldState) noexcept {
    if (worldState.activeViewMode != camera::ViewMode::OrbitalGlobe) {
        return false;
    }
    if (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0) {
        return true;
    }
    return worldState.pendingOrbitalWarpSeconds > 1.0e-9 &&
        computeReadyOrbitalWarpStepSeconds(
            worldState,
            worldState.pendingOrbitalWarpSeconds,
            worldState.pendingContinuousOrbitalWarpSeconds,
            worldState.isPendingOrbitalWarpGeological
        ) > 0.0;
}

void moveSurfaceCameraAndReanchor(
    SimulationWorldState& worldState,
    float deltaEastMeters,
    float deltaNorthMeters,
    float deltaUpMeters
) {
    worldState.cameraState.surfacePositionMeters.x += deltaEastMeters;
    worldState.cameraState.surfacePositionMeters.z -= deltaNorthMeters;

    constexpr float reanchorThresholdMeters = 4.0f;
    if (std::abs(worldState.cameraState.surfacePositionMeters.x) >= reanchorThresholdMeters ||
        std::abs(worldState.cameraState.surfacePositionMeters.z) >= reanchorThresholdMeters) {
        const double stepMeters = voxel::voxelSizeMeters;
        const std::int32_t shiftEastSteps =
            static_cast<std::int32_t>(std::trunc(static_cast<double>(worldState.cameraState.surfacePositionMeters.x) / stepMeters));
        const std::int32_t shiftNorthSteps =
            static_cast<std::int32_t>(std::trunc(static_cast<double>(-worldState.cameraState.surfacePositionMeters.z) / stepMeters));

        if (shiftEastSteps != 0 || shiftNorthSteps != 0) {
            const double shiftEastMeters = static_cast<double>(shiftEastSteps) * stepMeters;
            const double shiftNorthMeters = static_cast<double>(shiftNorthSteps) * stepMeters;

            const double previousGrainEast = worldState.surfaceAnchor.grainOriginEastMeters;
            const double previousGrainNorth = worldState.surfaceAnchor.grainOriginNorthMeters;
            const auto previousAnchor = worldState.surfaceAnchor;
            worldState.surfaceAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
                worldState.planetGrid,
                worldState.surfaceAnchor,
                shiftEastMeters,
                shiftNorthMeters
            );
            worldState.surfaceAnchor.grainOriginEastMeters = previousGrainEast + shiftEastMeters;
            worldState.surfaceAnchor.grainOriginNorthMeters = previousGrainNorth + shiftNorthMeters;
            worldState.surfaceAnchorGeneration += 1ULL;
            if (worldState.pendingCrosshairTeleport) {
                // Preserve a queued Shift+Click teleport ray across same-frame movement reanchors by translating
                // its origin and reprojecting its ECEF direction into the new anchor's local ENU basis (#110 P2).
                worldState.pendingTeleportRayOriginMeters.x -= static_cast<float>(shiftEastMeters);
                worldState.pendingTeleportRayOriginMeters.z += static_cast<float>(shiftNorthMeters);
                const glm::vec3 oldDir = worldState.pendingTeleportRayDirectionUnit;
                const auto dirEcef = simulation::math::addVectors(
                    simulation::math::addVectors(
                        simulation::math::scaleVector(previousAnchor.eastAxis, static_cast<double>(oldDir.x)),
                        simulation::math::scaleVector(previousAnchor.upAxis, static_cast<double>(oldDir.y))
                    ),
                    simulation::math::scaleVector(previousAnchor.northAxis, static_cast<double>(-oldDir.z))
                );
                const glm::vec3 reprojectedDir{
                    static_cast<float>(simulation::math::computeDotProduct(dirEcef, worldState.surfaceAnchor.eastAxis)),
                    static_cast<float>(simulation::math::computeDotProduct(dirEcef, worldState.surfaceAnchor.upAxis)),
                    static_cast<float>(-simulation::math::computeDotProduct(dirEcef, worldState.surfaceAnchor.northAxis)),
                };
                if (glm::length(reprojectedDir) > 1.0e-5f) {
                    worldState.pendingTeleportRayDirectionUnit = glm::normalize(reprojectedDir);
                }
                worldState.pendingTeleportAnchorGeneration = worldState.surfaceAnchorGeneration;
            }
            worldState.pendingGpuShiftEastMeters += shiftEastMeters;
            worldState.pendingGpuShiftNorthMeters += shiftNorthMeters;
            worldState.cameraState.surfacePositionMeters.x -= static_cast<float>(shiftEastMeters);
            worldState.cameraState.surfacePositionMeters.z += static_cast<float>(shiftNorthMeters);
            // Keep the local 32x32 D0 collision patch locked to world coordinates across the anchor shift.
            worldState.latestSurfaceProbeResult.patchCenterEastMeters -= static_cast<float>(shiftEastMeters);
            worldState.latestSurfaceProbeResult.patchCenterNorthMeters -= static_cast<float>(shiftNorthMeters);
        }
    }

    if (!worldState.cameraState.isWalkModeEnabled) {
        const auto& probe = worldState.latestSurfaceProbeResult;
        float groundElevation = probe.playerFootSurfaceHeightMeters;
        if (!std::isfinite(groundElevation)) {
            const auto anchorGroundSample = simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            groundElevation = static_cast<float>(anchorGroundSample.surfaceElevationOffsetMeters);
        }
        worldState.cameraState.surfacePositionMeters.y = std::clamp(
            worldState.cameraState.surfacePositionMeters.y + deltaUpMeters,
            groundElevation + worldState.cameraState.eyeHeightAboveSurfaceMeters + 0.18f,
            groundElevation + static_cast<float>(gpu::gpuSurfaceMaxFlyAltitudeMeters)
        );
    }
}

simulation::time::SimulationClock readWorldSimulationClock(const SimulationWorldState& worldState) noexcept {
    return simulation::time::resolveSynchronizedSimulationClock(
        worldState.elapsedSimulationClock,
        worldState.elapsedSimulationSeconds
    );
}

simulation::time::SimulationClock resolveWorldSimulationClock(SimulationWorldState& worldState) noexcept {
    const simulation::time::SimulationClock resolvedClock = readWorldSimulationClock(worldState);
    worldState.elapsedSimulationClock = resolvedClock;
    worldState.elapsedSimulationSeconds = simulation::time::toTotalSeconds(resolvedClock);
    return resolvedClock;
}

void setWorldSimulationClock(
    SimulationWorldState& worldState,
    const simulation::time::SimulationClock& simulationClock
) noexcept {
    const simulation::time::SimulationClock clampedClock =
        simulation::time::clampNonNegativeSimulationClock(simulationClock);
    worldState.elapsedSimulationClock = clampedClock;
    worldState.elapsedSimulationSeconds = simulation::time::toTotalSeconds(clampedClock);
}

void setWorldSimulationClockSeconds(
    SimulationWorldState& worldState,
    double epochSeconds,
    double localSeconds
) noexcept {
    setWorldSimulationClock(
        worldState,
        simulation::time::makeSimulationClock(epochSeconds, localSeconds)
    );
}

simulation::time::SimulationClock advanceWorldSimulationClock(
    SimulationWorldState& worldState,
    double deltaSeconds
) noexcept {
    const simulation::time::SimulationClock currentClock = resolveWorldSimulationClock(worldState);
    const simulation::time::SimulationClock updatedClock =
        simulation::time::advanceSimulationClock(currentClock, deltaSeconds);
    worldState.elapsedSimulationClock = updatedClock;
    worldState.elapsedSimulationSeconds = simulation::time::toTotalSeconds(updatedClock);
    return updatedClock;
}

double consumeFrameSimulationDeltaSeconds(
    SimulationWorldState& worldState,
    double frameDeltaSeconds
) noexcept {
    const bool executeSingleStep = worldState.pendingSingleStepCount > 0U;
    if (worldState.isSimulationPaused && !executeSingleStep) {
        return 0.0;
    }
    const double deltaSeconds = executeSingleStep
        ? (1.0 / 60.0)
        : std::clamp(frameDeltaSeconds, 0.001, 0.05);
    if (executeSingleStep) {
        worldState.pendingSingleStepCount -= 1U;
    }
    advanceWorldSimulationClock(worldState, deltaSeconds);
    worldState.completedSimulationSteps += 1ULL;
    return deltaSeconds;
}

std::uint32_t consumeDeterministicMicroStepCount(
    SimulationWorldState& worldState,
    double frameDeltaSeconds,
    std::uint32_t maximumStepsPerFrame
) noexcept {
    if (worldState.pendingSingleStepCount > 0U) {
        worldState.pendingSingleStepCount -= 1U;
        worldState.microStepAccumulatorSeconds = 0.0;
        return 1U;
    }
    if (worldState.isSimulationPaused) {
        return 0U;
    }
    const double clampedFrame = std::clamp(frameDeltaSeconds, 0.0, 0.1);
    worldState.microStepAccumulatorSeconds += clampedFrame;
    std::uint32_t stepCount = 0U;
    while (worldState.microStepAccumulatorSeconds >= kCanonicalMicroStepSeconds &&
           stepCount < maximumStepsPerFrame) {
        worldState.microStepAccumulatorSeconds -= kCanonicalMicroStepSeconds;
        ++stepCount;
    }
    if (stepCount == maximumStepsPerFrame &&
        worldState.microStepAccumulatorSeconds > kCanonicalMicroStepSeconds) {
        worldState.microStepAccumulatorSeconds = kCanonicalMicroStepSeconds;
    }
    return stepCount;
}

SurfaceReliefEnvelope computePlanetarySurfaceReliefEnvelope(const SimulationWorldState& worldState) noexcept {
    const auto& config = worldState.planetConfiguration;
    const auto& interior = config.interiorConfiguration;
    const double planetRadius = std::max(config.planetRadiusMeters, 1.0);

    // Bedrock elevation is clamped to [-maxRelief, +maxRelief] in InteriorThermalCommon.slang;
    // also include the Airy chemical-crust buoyancy upper bound for custom crust configurations.
    const double isostaticReliefBound = std::max(interior.maximumIsostaticReliefMeters, 100.0);
    const double mantleDensity = std::max(interior.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double felsicDensity = std::clamp(
        interior.felsicCrustReferenceDensityKilogramsPerCubicMeter,
        100.0,
        mantleDensity
    );
    const double airyCrustBuoyancyBound =
        std::max(0.0, interior.maximumChemicalCrustThicknessMeters) * ((mantleDensity - felsicDensity) / mantleDensity);
    const double bedrockHalfRangeMeters = std::max(isostaticReliefBound, airyCrustBuoyancyBound);

    // Surface elevation offset is (bedrock + fluidDepth) - referenceFluidDepthMeters.
    // Account for dry columns (-refDepth), basin fluid pooling / wave crests (+max(refDepth, 4 * waveAmp)),
    // and D3's local Airy reference depth wave headroom (256 m).
    const double referenceFluidDepthMeters = std::max(config.referenceFluidDepthMeters, 0.0);
    const double fluidMaxExcessMeters = std::max(
        referenceFluidDepthMeters,
        4.0 * std::abs(config.initialWaveAmplitudeMeters)
    );
    const double localDomainHeadroomMeters = static_cast<double>(gpu::gpuSurfaceDomainReferenceDepthMeters[3U]);

    double minElevationMeters = -(bedrockHalfRangeMeters + referenceFluidDepthMeters + localDomainHeadroomMeters);
    double maxElevationMeters = bedrockHalfRangeMeters + fluidMaxExcessMeters + localDomainHeadroomMeters;

    const auto& diag = worldState.latestPlanetDiagnostics;
    if (diag.maximumDepthMeters > 0.0 ||
        diag.maximumBedrockElevationMeters != 0.0 ||
        diag.minimumBedrockElevationMeters != 0.0) {
        const double observedMax =
            diag.maximumBedrockElevationMeters +
            std::max(diag.maximumDepthMeters - referenceFluidDepthMeters, 0.0) +
            localDomainHeadroomMeters;
        const double observedMin =
            diag.minimumBedrockElevationMeters +
            std::min(diag.minimumDepthMeters - referenceFluidDepthMeters, 0.0) -
            localDomainHeadroomMeters;
        maxElevationMeters = std::max(maxElevationMeters, observedMax);
        minElevationMeters = std::min(minElevationMeters, observedMin);
    }

    // Keep inner envelope sphere radius R_min = planetRadius + minElevationMeters >= 1.0 m.
    minElevationMeters = std::max(minElevationMeters, -(planetRadius - 1.0));
    return SurfaceReliefEnvelope{minElevationMeters, maxElevationMeters};
}

FrameDiagnosticReport buildFrameDiagnosticReport(
    SimulationWorldState& worldState,
    const gpu::GpuSurfaceProbeResult& probeResult,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond
) noexcept {
    worldState.latestSurfaceProbeResult = probeResult;

    FrameDiagnosticReport report{};
    report.activeViewMode = worldState.activeViewMode;
    report.isSimulationPaused = worldState.isSimulationPaused;
    report.isWalkModeEnabled = worldState.cameraState.isWalkModeEnabled;
    report.isLandingTransitionInProgress =
        worldState.pendingSurfaceTransition.pendingRegionSwitch ||
        worldState.pendingSurfaceTransition.isReplayInProgress;
    report.landingTransitionProgressFraction = worldState.pendingSurfaceTransition.replayProgressFraction;
    report.isOrbitalWarpActive = hasActiveOrbitalTimeWarpWork(worldState);
    report.orbitalWarpRateSecondsPerRealSecond = worldState.orbitalWarpRateSecondsPerRealSecond;
    report.isOrbitalFlatMapEnabled = worldState.cameraState.orbitalFlatMapEnabled;
    report.activeOrbitalDiagnosticOverlayMode = worldState.cameraState.orbitalDiagnosticOverlayMode;
    report.frameRateFramesPerSecond = frameRateFramesPerSecond;
    report.gpuDispatchMilliseconds = worldState.lastGpuDispatchMilliseconds;
    report.gpuPlanetCellCount = worldState.planetGrid.totalCellCount;
    report.gpuSurfaceCellCount = gpu::gpuSurfaceTotalCellCount;
    report.performanceCoreWorkerCount =
        worldState.performanceThreadPool ? worldState.performanceThreadPool->workerCount() : 0U;
    report.efficiencyCoreWorkerCount =
        worldState.efficiencyThreadPool ? worldState.efficiencyThreadPool->workerCount() : 0U;

    report.planetDiagnostics = worldState.latestPlanetDiagnostics;
    report.planetDiagnostics.elapsedSimulationClock = readWorldSimulationClock(worldState);
    report.planetDiagnostics.elapsedTimeSeconds =
        simulation::time::toTotalSeconds(report.planetDiagnostics.elapsedSimulationClock);
    report.planetDiagnostics.completedStepCount = worldState.completedSimulationSteps;
    report.landedAnchor = worldState.surfaceAnchor;

    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels) {
        const double cameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
        const bool localDomainsVisible = gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(cameraHeightMeters);
        const bool hasValidCurrentGenerationCrosshairSample =
            probeResult.hasCrosshairRaySample &&
            (!worldState.requiresGpuSurfaceReset ||
             !probeResult.hasRayMetadata ||
             probeResult.probeAnchorGeneration == worldState.surfaceAnchorGeneration);
        if (localDomainsVisible && hasValidCurrentGenerationCrosshairSample && probeResult.hitFoundFlag > 0.5f) {
            const double surfaceHeightMeters = static_cast<double>(probeResult.hitSurfaceHeightMeters);
            const std::int64_t totalSixteenths =
                static_cast<std::int64_t>(std::floor(surfaceHeightMeters / voxel::surfaceLayerStepMeters));
            const std::int32_t voxelTopIndex = static_cast<std::int32_t>(totalSixteenths >> 4);
            const std::uint8_t sixteenths = static_cast<std::uint8_t>(totalSixteenths & 15);
            const double temperatureKelvin = static_cast<double>(probeResult.temperatureKelvin);
            const double velocityEast = static_cast<double>(probeResult.velocityEastMetersPerSecond);
            const double velocityNorth = static_cast<double>(probeResult.velocityNorthMetersPerSecond);

            voxel::VoxelColumnSample sample{};
            sample.hasValidHit = true;
            sample.localEastMeters = static_cast<double>(probeResult.hitEastMeters);
            sample.localNorthMeters = static_cast<double>(probeResult.hitNorthMeters);
            sample.integerVoxelTopIndex = voxelTopIndex;
            sample.surfaceLayerSixteenths = sixteenths;
            sample.surfaceLayerMillimeters = static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters * 1000.0;
            sample.quantizedSurfaceHeightMeters =
                static_cast<double>(voxelTopIndex) * voxel::voxelSizeMeters +
                static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters;
            sample.continuousSurfaceHeightMeters = surfaceHeightMeters;
            const std::uint32_t gpuMaterialSlot = static_cast<std::uint32_t>(
                std::clamp(std::lround(static_cast<double>(probeResult.gpuMaterialIndex)), 0L, 127L)
            );
            sample.materialIdentifier = simulation::material::decodeGpuMaterialTableIndex(gpuMaterialSlot);
            sample.fluidDepthMeters = static_cast<double>(probeResult.fluidDepthMeters);
            sample.bedrockElevationMeters = static_cast<double>(probeResult.bedrockElevationMeters);
            sample.temperatureKelvin = temperatureKelvin;
            sample.solidFraction = std::clamp(static_cast<double>(probeResult.solidFraction), 0.0, 1.0);
            sample.densityKilogramsPerCubicMeter = simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
                sample.materialIdentifier,
                temperatureKelvin
            );
            sample.viscosityPascalSeconds = simulation::material::computeSuspensionDynamicViscosityPascalSeconds(
                worldState.currentPlanetState.primaryFluidMaterial,
                temperatureKelvin,
                sample.solidFraction
            );
            sample.flowEastMetersPerSecond = velocityEast;
            sample.flowNorthMetersPerSecond = velocityNorth;
            sample.flowSpeedMetersPerSecond = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
            sample.depthRateMetersPerSecond = static_cast<double>(probeResult.depthRateMetersPerSecond);
            sample.temperatureRateKelvinPerSecond = static_cast<double>(probeResult.temperatureRateKelvinPerSecond);
            const auto materialProperties = simulation::material::getMaterialProperties(sample.materialIdentifier);
            sample.outgoingLongwaveFluxWattsPerSquareMeter =
                simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                    materialProperties.thermalEmissivity,
                    temperatureKelvin,
                    worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
                );
            report.inspectedVoxelColumn = sample;
        } else if (!localDomainsVisible || hasValidCurrentGenerationCrosshairSample) {
            // Physically displaced 1:1 planet horizon fallback strictly beyond Domain 3 (+-16.3 km, #107).
            // Never accepts a reference-sphere exit root when standing inside a depression or aiming into sky.
            const camera::CameraRay crosshairRay = camera::computeCameraRayFromNormalizedScreen(
                worldState.cameraState,
                camera::ViewMode::SurfaceVoxels,
                viewportAspectRatio,
                0.5f,
                0.5f
            );
            const double planetRadius = std::max(worldState.planetConfiguration.planetRadiusMeters, 1.0);
            const double ox = static_cast<double>(crosshairRay.origin.x);
            const double h0 = static_cast<double>(crosshairRay.origin.y);
            const double oy = h0 + planetRadius;
            const double oz = static_cast<double>(crosshairRay.origin.z);
            const double dx = static_cast<double>(crosshairRay.directionUnit.x);
            const double dy = static_cast<double>(crosshairRay.directionUnit.y);
            const double dz = static_cast<double>(crosshairRay.directionUnit.z);

            // Exclude Domain 3's active horizontal footprint while local domains D0..D3 are rendered (altitude <= 40 km),
            // sharing the exact visibility predicate with WorldRenderer and the GPU probe branch above. Above 40 km
            // D0..D3 are hidden so full-sphere planetary horizon rays start at 0 m even within the 45 km probe range (#120).
            const double e0 = ox;
            const double n0 = -oz;
            const double de = dx;
            const double dn = -dz;
            double tStart = 0.0;
            if (localDomainsVisible) {
                const double d3CenterE = -static_cast<double>(probeResult.domain3RemainderEastMeters);
                const double d3CenterN = -static_cast<double>(probeResult.domain3RemainderNorthMeters);
                const double d3HalfExtent = gpu::gpuSurfaceHorizonClipHalfExtentMeters;
                const double d3MinE = d3CenterE - d3HalfExtent;
                const double d3MaxE = d3CenterE + d3HalfExtent;
                const double d3MinN = d3CenterN - d3HalfExtent;
                const double d3MaxN = d3CenterN + d3HalfExtent;
                if (e0 > d3MinE && e0 < d3MaxE && n0 > d3MinN && n0 < d3MaxN) {
                    const double tExitE = (std::abs(de) > 1.0e-9)
                        ? (((de > 0.0 ? d3MaxE : d3MinE) - e0) / de)
                        : 1.0e30;
                    const double tExitN = (std::abs(dn) > 1.0e-9)
                        ? (((dn > 0.0 ? d3MaxN : d3MinN) - n0) / dn)
                        : 1.0e30;
                    tStart = std::min(tExitE, tExitN);
                }
            }

            // Analytic ray-sphere bracket against the derived planetary relief shell [R + minElev, R + maxElev] (#120).
            // Units: meters; reference datum: 0 m == planetRadiusMeters. Valid for all supported SurfaceVoxels flight
            // altitudes (0 .. gpuSurfaceMaxFlyAltitudeMeters = 30,000 km) and planetary configurations whose geometric
            // limb distance stays within gpuSurfaceRenderFarPlaneMeters (60,000 km).
            // Measurable CPU cost cap: 0 planet samples for true-sky rays missing the outer relief sphere;
            // at most 1 + kHorizonRayMarchMaxSteps (64) + kHorizonRayBisectionIterations (10) = 75 samples worst-case.
            const SurfaceReliefEnvelope reliefEnvelope = computePlanetarySurfaceReliefEnvelope(worldState);
            const double maxReliefMeters = reliefEnvelope.maxSurfaceElevationMeters;
            const double minReliefMeters = reliefEnvelope.minSurfaceElevationMeters;
            const double b = ox * dx + oy * dy + oz * dz;
            const double cOuter =
                (ox * ox + oz * oz) +
                (h0 - maxReliefMeters) * (2.0 * planetRadius + h0 + maxReliefMeters);
            const double discOuter = b * b - cOuter;

            const double cInner =
                (ox * ox + oz * oz) +
                (h0 - minReliefMeters) * (2.0 * planetRadius + h0 + minReliefMeters);
            const double reliefShellChordSquared =
                (maxReliefMeters - minReliefMeters) * (2.0 * planetRadius + maxReliefMeters + minReliefMeters);
            const double geometricHorizonLimitMeters =
                std::sqrt(std::max(0.0, cInner)) + std::sqrt(std::max(0.0, reliefShellChordSquared));
            const double maxReachableRayDistanceMeters =
                std::min(geometricHorizonLimitMeters, gpu::gpuSurfaceRenderFarPlaneMeters);

            if (tStart < maxReachableRayDistanceMeters && discOuter >= 0.0) {
                const double sqrtOuter = std::sqrt(discOuter);
                const double tEnterOuter = -b - sqrtOuter;
                const double tExitOuter = -b + sqrtOuter;
                const double tBegin = std::max(tStart, tEnterOuter);
                double tEnd = std::min(tExitOuter, maxReachableRayDistanceMeters);

                const double discInner = b * b - cInner;
                if (discInner >= 0.0) {
                    const double tEnterInner = -b - std::sqrt(discInner);
                    if (tEnterInner > tBegin) {
                        tEnd = std::min(tEnd, tEnterInner);
                    }
                }

                if (tEnd > tBegin) {
                    auto evaluateHorizonClearance = [&](
                        double rayDistance,
                        simulation::planet::PlanetContinuousSample& outPlanetSample,
                        double& outEast,
                        double& outNorth
                    ) noexcept -> double {
                        const double e = ox + dx * rayDistance;
                        const double n = -(oz + dz * rayDistance);
                        const double hTerm = h0 + dy * rayDistance;
                        const double upPlusR = planetRadius + hTerm;
                        const double rSqMinusRSq = e * e + n * n + hTerm * (2.0 * planetRadius + hTerm);
                        const double r = std::sqrt(e * e + n * n + upPlusR * upPlusR);
                        const double rayAltitudeMeters = rSqMinusRSq / (r + planetRadius);
                        const simulation::math::Vector3Double hitDirection = simulation::math::normalizeVector(
                            simulation::math::addVectors(
                                simulation::math::addVectors(
                                    simulation::math::scaleVector(worldState.surfaceAnchor.eastAxis, e),
                                    simulation::math::scaleVector(worldState.surfaceAnchor.northAxis, n)
                                ),
                                simulation::math::scaleVector(worldState.surfaceAnchor.upAxis, upPlusR)
                            )
                        );
                        outPlanetSample = simulation::planet::samplePlanetContinuousAtDirection(
                            worldState.planetGrid,
                            worldState.planetConfiguration,
                            worldState.currentPlanetState,
                            hitDirection
                        );
                        outEast = e;
                        outNorth = n;
                        return rayAltitudeMeters - outPlanetSample.surfaceElevationOffsetMeters;
                    };

                    bool foundHorizonHit = false;
                    double hitEast = 0.0;
                    double hitNorth = 0.0;
                    simulation::planet::PlanetContinuousSample hitPlanetSample{};

                    double prevT = tBegin;
                    double prevEast = 0.0;
                    double prevNorth = 0.0;
                    simulation::planet::PlanetContinuousSample prevSample{};
                    double prevClearance = evaluateHorizonClearance(prevT, prevSample, prevEast, prevNorth);
                    // Never treat an already-underground D3 exit boundary (prevClearance <= 0 at tBegin)
                    // as a planetary surface intersection: only genuine above-to-below crossings along
                    // the planetary ray beyond D3 qualify as valid horizon hits (#120).
                    constexpr int kHorizonRayMarchMaxSteps = 64;
                    constexpr int kHorizonRayBisectionIterations = 10;
                    // When entering the relief shell from outside (e.g. high altitude / orbital space), step
                    // uniformly across [tEnterOuter, tEnd] so grazing limb rays keep <= ~3 m chord sagitta;
                    // when starting inside the shell near D3, cluster quadratically near tStart.
                    const bool startsOutsideReliefShell = (tEnterOuter >= tStart);
                    for (int stepIndex = 1; stepIndex <= kHorizonRayMarchMaxSteps; ++stepIndex) {
                        const double u = static_cast<double>(stepIndex) / static_cast<double>(kHorizonRayMarchMaxSteps);
                        const double weight = startsOutsideReliefShell ? u : (u * u);
                        const double currT = tBegin + (tEnd - tBegin) * weight;
                        double currEast = 0.0;
                        double currNorth = 0.0;
                        simulation::planet::PlanetContinuousSample currSample{};
                        const double currClearance =
                            evaluateHorizonClearance(currT, currSample, currEast, currNorth);
                        if (prevClearance > 0.0 && currClearance <= 0.0) {
                            double lo = prevT;
                            double hi = currT;
                            for (int iter = 0; iter < kHorizonRayBisectionIterations; ++iter) {
                                const double mid = 0.5 * (lo + hi);
                                double midEast = 0.0;
                                double midNorth = 0.0;
                                simulation::planet::PlanetContinuousSample midSample{};
                                const double midClearance =
                                    evaluateHorizonClearance(mid, midSample, midEast, midNorth);
                                if (midClearance <= 0.0) {
                                    hi = mid;
                                    hitEast = midEast;
                                    hitNorth = midNorth;
                                    hitPlanetSample = midSample;
                                } else {
                                    lo = mid;
                                }
                            }
                            if (hi == currT) {
                                hitEast = currEast;
                                hitNorth = currNorth;
                                hitPlanetSample = currSample;
                            }
                            foundHorizonHit = true;
                            break;
                        }
                        prevT = currT;
                        prevClearance = currClearance;
                    }

                    if (foundHorizonHit) {
                        const auto eq = simulation::material::equilibratePhaseFromEnthalpy(
                            hitPlanetSample.specificEnthalpyEquivalentKelvin,
                            worldState.currentPlanetState.primaryFluidMaterial
                        );
                        const double surfaceHeightMeters = hitPlanetSample.surfaceElevationOffsetMeters;
                        const std::int64_t totalSixteenths =
                            static_cast<std::int64_t>(std::floor(surfaceHeightMeters / voxel::surfaceLayerStepMeters));
                        const std::int32_t voxelTopIndex = static_cast<std::int32_t>(totalSixteenths >> 4);
                        const std::uint8_t sixteenths = static_cast<std::uint8_t>(totalSixteenths & 15);

                        voxel::VoxelColumnSample sample{};
                        sample.hasValidHit = true;
                        sample.localEastMeters = hitEast;
                        sample.localNorthMeters = hitNorth;
                        sample.integerVoxelTopIndex = voxelTopIndex;
                        sample.surfaceLayerSixteenths = sixteenths;
                        sample.surfaceLayerMillimeters =
                            static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters * 1000.0;
                        sample.quantizedSurfaceHeightMeters =
                            static_cast<double>(voxelTopIndex) * voxel::voxelSizeMeters +
                            static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters;
                        sample.continuousSurfaceHeightMeters = surfaceHeightMeters;
                        sample.materialIdentifier = eq.effectiveMaterialIdentifier;
                        sample.fluidDepthMeters = hitPlanetSample.fluidDepthMeters;
                        sample.bedrockElevationMeters = hitPlanetSample.bedrockElevationMeters;
                        sample.temperatureKelvin = hitPlanetSample.temperatureKelvin;
                        sample.solidFraction = hitPlanetSample.solidFraction;
                        sample.densityKilogramsPerCubicMeter =
                            simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
                                sample.materialIdentifier,
                                sample.temperatureKelvin
                            );
                        sample.viscosityPascalSeconds =
                            simulation::material::computeSuspensionDynamicViscosityPascalSeconds(
                                worldState.currentPlanetState.primaryFluidMaterial,
                                sample.temperatureKelvin,
                                sample.solidFraction
                            );
                        sample.flowEastMetersPerSecond = hitPlanetSample.flowEastMetersPerSecond;
                        sample.flowNorthMetersPerSecond = hitPlanetSample.flowNorthMetersPerSecond;
                        sample.flowSpeedMetersPerSecond = hitPlanetSample.flowSpeedMetersPerSecond;
                        const auto materialProperties =
                            simulation::material::getMaterialProperties(sample.materialIdentifier);
                        sample.outgoingLongwaveFluxWattsPerSquareMeter =
                            simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                                materialProperties.thermalEmissivity,
                                sample.temperatureKelvin,
                                worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
                            );
                        report.inspectedVoxelColumn = sample;
                    }
                }
            }
        }
    } else {
        globe::GlobeRaycastHit globeHit{};
        if (worldState.cameraState.orbitalFlatMapEnabled) {
            globeHit = globe::raycastOrbitalFlatMap(
                pointerNormalizedX,
                pointerNormalizedY,
                viewportAspectRatio,
                worldState.cameraState.orbitalFlatCenterLonRadians,
                worldState.cameraState.orbitalFlatCenterLatRadians,
                worldState.cameraState.orbitalFlatZoom
            );
        } else {
            const camera::CameraRay ray = camera::computeCameraRayFromNormalizedScreen(
                worldState.cameraState,
                camera::ViewMode::OrbitalGlobe,
                viewportAspectRatio,
                pointerNormalizedX,
                pointerNormalizedY
            );
            globeHit = globe::raycastOrbitalGlobe(ray.origin, ray.directionUnit, orbitalGlobeRenderRadius);
        }
        if (globeHit.hasValidHit) {
            report.hasInspectedPlanetCell = true;
            report.inspectedPlanetCell = simulation::planet::samplePlanetAtDirection(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.currentPlanetState,
                globeHit.unitDirection
            );
        }
    }

    return report;
}

} // namespace derivean::engine::world
