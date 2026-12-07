// Cohesive world lifecycle, landing transitions, deterministic 1/60 s micro-step accumulator, orbital time-warp queue, and displaced horizon crosshair fallback (703 lines).
#include "world/fn/SimulationWorldFunctions.hpp"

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
    worldState.lastSyncedPlanetTimeSeconds = 0.0;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );

    const simulation::math::Vector3Double initialLandingDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(14.0, 22.0);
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
    worldState.lastSyncedPlanetTimeSeconds = 0.0;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );
    worldState.elapsedSimulationSeconds = 0.0;
    worldState.completedSimulationSteps = 0ULL;
    worldState.pendingSingleStepCount = 0U;
    worldState.pendingRadiativeTimeJumpSeconds = 0.0;
    worldState.microStepAccumulatorSeconds = 0.0;
    worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
    worldState.pendingOrbitalWarpSeconds = 0.0;
    worldState.orbitalMacroEpoch = 0ULL;
    worldState.activeSurfaceBufferMacroEpoch = 0ULL;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    worldState.pendingSurfaceTransition = SurfaceLandingTransition{};
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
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

    const auto landingSample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState, normalizedTarget
    );
    worldState.cameraState.surfacePitchRadians = -0.14f;
    worldState.cameraState.surfacePositionMeters = glm::vec3{
        0.0f,
        static_cast<float>(landingSample.surfaceElevationOffsetMeters) +
            worldState.cameraState.eyeHeightAboveSurfaceMeters,
        0.0f,
    };
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;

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
            worldState.surfaceAnchor = previousAnchor;
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            return;
        }
        if (!worldState.pendingSurfaceTransition.isReplayInProgress) {
            worldState.activeViewMode = camera::ViewMode::SurfaceVoxels;
        }
        return;
    }

    // Case 2: Any new planetary landing (nearby or distant) goes through the region transition manager so
    // the departing site's live fine detail is ALWAYS cached before shifting or switching, and any catch-up
    // replay is budgeted across frames before publishing SurfaceVoxels.
    // Project geodesic arc displacement into previousAnchor's tangent basis, and parallel-transport the
    // local basis on nearby shifts (< 12 km) so world-space coordinates stay locked even across poles (#72).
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
    worldState.surfaceAnchor = targetAnchor;
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
}

void switchActiveViewMode(SimulationWorldState& worldState, camera::ViewMode targetViewMode) {
    if (targetViewMode != camera::ViewMode::OrbitalGlobe) {
        // Macro deep-time warp runs strictly in OrbitalGlobe view.
        worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
        worldState.pendingOrbitalWarpSeconds = 0.0;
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
    worldState.pendingOrbitalWarpSeconds += durationSeconds;
}

void setOrbitalWarpRate(SimulationWorldState& worldState, double rateSecondsPerRealSecond) noexcept {
    const double clampedRate = std::max(0.0, rateSecondsPerRealSecond);
    worldState.orbitalWarpRateSecondsPerRealSecond = clampedRate;
    if (clampedRate > 0.0) {
        worldState.activeViewMode = camera::ViewMode::OrbitalGlobe;
        worldState.isSimulationPaused = false;
    }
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
            groundElevation + 30000000.0f
        );
    }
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
    worldState.elapsedSimulationSeconds += deltaSeconds;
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
    report.isOrbitalWarpActive =
        worldState.activeViewMode == camera::ViewMode::OrbitalGlobe &&
        (worldState.pendingOrbitalWarpSeconds > 0.0 ||
         (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0));
    report.orbitalWarpRateSecondsPerRealSecond = worldState.orbitalWarpRateSecondsPerRealSecond;
    report.frameRateFramesPerSecond = frameRateFramesPerSecond;
    report.gpuDispatchMilliseconds = worldState.lastGpuDispatchMilliseconds;
    report.gpuPlanetCellCount = worldState.planetGrid.totalCellCount;
    report.gpuSurfaceCellCount = gpu::gpuSurfaceTotalCellCount;
    report.performanceCoreWorkerCount =
        worldState.performanceThreadPool ? worldState.performanceThreadPool->workerCount() : 0U;
    report.efficiencyCoreWorkerCount =
        worldState.efficiencyThreadPool ? worldState.efficiencyThreadPool->workerCount() : 0U;

    report.planetDiagnostics = worldState.latestPlanetDiagnostics;
    report.planetDiagnostics.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
    report.planetDiagnostics.completedStepCount = worldState.completedSimulationSteps;
    report.landedAnchor = worldState.surfaceAnchor;

    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels) {
        if (probeResult.hitFoundFlag > 0.5f) {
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
        } else {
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

            // Compute exit distance past Domain 3's horizontal footprint so fallback hits never land inside D3.
            constexpr double d3FallbackMinHalfExtentMeters = 16300.0;
            const double e0 = ox;
            const double n0 = -oz;
            const double de = dx;
            const double dn = -dz;
            double tStart = 0.0;
            if (std::abs(e0) < d3FallbackMinHalfExtentMeters && std::abs(n0) < d3FallbackMinHalfExtentMeters) {
                const double tExitE = (std::abs(de) > 1.0e-9)
                    ? (((de > 0.0 ? d3FallbackMinHalfExtentMeters : -d3FallbackMinHalfExtentMeters) - e0) / de)
                    : 1.0e30;
                const double tExitN = (std::abs(dn) > 1.0e-9)
                    ? (((dn > 0.0 ? d3FallbackMinHalfExtentMeters : -d3FallbackMinHalfExtentMeters) - n0) / dn)
                    : 1.0e30;
                tStart = std::min(tExitE, tExitN);
            }

            constexpr double maxTerrainReliefBandMeters = 30000.0;
            constexpr double maxHorizonRayDistanceMeters = 3000000.0;
            const double b = ox * dx + oy * dy + oz * dz;
            const double cOuter =
                (ox * ox + oz * oz) +
                (h0 - maxTerrainReliefBandMeters) * (2.0 * planetRadius + h0 + maxTerrainReliefBandMeters);
            const double discOuter = b * b - cOuter;
            if (tStart < maxHorizonRayDistanceMeters && discOuter >= 0.0) {
                const double sqrtOuter = std::sqrt(discOuter);
                const double tEnterOuter = -b - sqrtOuter;
                const double tExitOuter = -b + sqrtOuter;
                const double tBegin = std::max(tStart, tEnterOuter);
                double tEnd = std::min(tExitOuter, maxHorizonRayDistanceMeters);

                const double cInner =
                    (ox * ox + oz * oz) +
                    (h0 + maxTerrainReliefBandMeters) * (2.0 * planetRadius + h0 - maxTerrainReliefBandMeters);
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
                    if (prevClearance <= 0.0 && dy < 0.0) {
                        foundHorizonHit = true;
                        hitEast = prevEast;
                        hitNorth = prevNorth;
                        hitPlanetSample = prevSample;
                    } else {
                        constexpr int marchSteps = 64;
                        for (int stepIndex = 1; stepIndex <= marchSteps; ++stepIndex) {
                            const double u = static_cast<double>(stepIndex) / static_cast<double>(marchSteps);
                            const double currT = tBegin + (tEnd - tBegin) * (u * u);
                            double currEast = 0.0;
                            double currNorth = 0.0;
                            simulation::planet::PlanetContinuousSample currSample{};
                            const double currClearance =
                                evaluateHorizonClearance(currT, currSample, currEast, currNorth);
                            if (prevClearance > 0.0 && currClearance <= 0.0) {
                                double lo = prevT;
                                double hi = currT;
                                for (int iter = 0; iter < 10; ++iter) {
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
