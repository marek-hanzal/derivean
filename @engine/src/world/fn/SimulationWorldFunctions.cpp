#include "world/fn/SimulationWorldFunctions.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "fluid/fn/NestedFluidCascadeSolver.hpp"
#include "globe/fn/BuildPlanetGlobeMesh.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "planet/fn/AdvancePlanetMagmaOcean.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/BuildVoxelPatchMesh.hpp"
#include "voxel/fn/RaycastVoxelPatch.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean::engine::world {

namespace {

void rebuildActiveViewMesh(SimulationWorldState& worldState) {
    const auto meshStart = std::chrono::steady_clock::now();
    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels) {
        voxel::buildPlanetSurfaceRingsMesh(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.planetState,
            worldState.fluidCascade,
            worldState.surfaceAnchor,
            *worldState.fluidWorkerPool,
            worldState.surfaceVoxelMesh
        );
    } else {
        globe::buildPlanetGlobeMesh(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.planetState,
            worldState.surfaceAnchor,
            worldState.orbitalGlobeMesh
        );
    }
    const auto meshEnd = std::chrono::steady_clock::now();
    worldState.lastMeshBuildMilliseconds =
        std::chrono::duration<double, std::milli>(meshEnd - meshStart).count();
    worldState.meshesRequireUpload = true;
}

float sampleLocalSurfaceHeightUnderCamera(const SimulationWorldState& worldState) noexcept {
    constexpr std::uint32_t ringWidth = fluid::NestedFluidCascade::ringColumnCount;
    const double cellStep = voxel::voxelSizeMeters;
    const double halfWidth = 0.5 * static_cast<double>(ringWidth) * cellStep;

    const double cameraEast = static_cast<double>(worldState.cameraState.surfacePositionMeters.x);
    const double cameraNorth = -static_cast<double>(worldState.cameraState.surfacePositionMeters.z);

    const std::uint32_t eastIndex = static_cast<std::uint32_t>(
        std::clamp(std::floor((cameraEast + halfWidth) / cellStep), 0.0, static_cast<double>(ringWidth - 1U))
    );
    const std::uint32_t northIndex = static_cast<std::uint32_t>(
        std::clamp(std::floor((cameraNorth + halfWidth) / cellStep), 0.0, static_cast<double>(ringWidth - 1U))
    );
    const std::size_t columnIndex = static_cast<std::size_t>(northIndex) * ringWidth + eastIndex;
    return worldState.fluidCascade.scratchFineTopHeightMeters[columnIndex];
}

} // namespace

SimulationWorldState createInitialSimulationWorld(std::uint64_t randomSeed) {
    SimulationWorldState worldState{};
    worldState.planetConfiguration.randomSeed = randomSeed;
    worldState.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
        worldState.planetConfiguration.subdivisionLevel,
        worldState.planetConfiguration.planetRadiusMeters,
        worldState.planetConfiguration.lloydRelaxationIterations
    );
    worldState.planetState = simulation::planet::initializePlanetState(
        worldState.planetGrid,
        worldState.planetConfiguration
    );

    const simulation::math::Vector3Double initialLandingDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(14.0, 22.0);
    worldState.surfaceAnchor = voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, initialLandingDirection);
    worldState.fluidWorkerPool = std::make_unique<fluid::FluidWorkerPool>();
    worldState.fluidCascade = fluid::initializeNestedFluidCascade(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState,
        worldState.surfaceAnchor
    );

    voxel::buildPlanetSurfaceRingsMesh(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState,
        worldState.fluidCascade,
        worldState.surfaceAnchor,
        *worldState.fluidWorkerPool,
        worldState.surfaceVoxelMesh
    );
    globe::buildPlanetGlobeMesh(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState,
        worldState.surfaceAnchor,
        worldState.orbitalGlobeMesh
    );
    worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, worldState.cameraState.eyeHeightAboveSurfaceMeters, 0.0f};
    worldState.meshesRequireUpload = true;
    return worldState;
}

void resetSimulationWorld(SimulationWorldState& worldState) {
    worldState.planetState = simulation::planet::initializePlanetState(
        worldState.planetGrid,
        worldState.planetConfiguration
    );
    worldState.fluidCascade = fluid::initializeNestedFluidCascade(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState,
        worldState.surfaceAnchor
    );
    worldState.pendingSingleStepCount = 0U;
    rebuildActiveViewMesh(worldState);
}

void landAtPlanetDirection(
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& unitDirection
) {
    worldState.surfaceAnchor = voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, unitDirection);
    worldState.fluidCascade = fluid::initializeNestedFluidCascade(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState,
        worldState.surfaceAnchor
    );
    worldState.activeViewMode = camera::ViewMode::SurfaceVoxels;
    worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, worldState.cameraState.eyeHeightAboveSurfaceMeters, 0.0f};
    worldState.cameraState.surfacePitchRadians = -0.14f;
    rebuildActiveViewMesh(worldState);
    if (worldState.cameraState.isWalkModeEnabled) {
        worldState.cameraState.surfacePositionMeters.y =
            sampleLocalSurfaceHeightUnderCamera(worldState) + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    }
}

void switchActiveViewMode(SimulationWorldState& worldState, camera::ViewMode targetViewMode) {
    worldState.activeViewMode = targetViewMode;
    rebuildActiveViewMesh(worldState);
}

void moveSurfaceCameraAndReanchor(
    SimulationWorldState& worldState,
    float deltaEastMeters,
    float deltaNorthMeters,
    float deltaUpMeters
) {
    worldState.cameraState.surfacePositionMeters.x += deltaEastMeters;
    worldState.cameraState.surfacePositionMeters.z -= deltaNorthMeters;

    constexpr float reanchorThresholdMeters = 1.0f;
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

            worldState.surfaceAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
                worldState.planetGrid,
                worldState.surfaceAnchor,
                shiftEastMeters,
                shiftNorthMeters
            );
            fluid::shiftNestedFluidCascadeByLocalMeters(worldState.fluidCascade, shiftEastMeters, shiftNorthMeters);
            worldState.cameraState.surfacePositionMeters.x -= static_cast<float>(shiftEastMeters);
            worldState.cameraState.surfacePositionMeters.z += static_cast<float>(shiftNorthMeters);
            rebuildActiveViewMesh(worldState);
        }
    }

    if (worldState.cameraState.isWalkModeEnabled) {
        const float surfaceHeightMeters = sampleLocalSurfaceHeightUnderCamera(worldState);
        worldState.cameraState.surfacePositionMeters.y =
            surfaceHeightMeters + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    } else {
        worldState.cameraState.surfacePositionMeters.y =
            std::clamp(worldState.cameraState.surfacePositionMeters.y + deltaUpMeters, 0.5f, 50000.0f);
    }
}

void stepSimulationWorld(SimulationWorldState& worldState, double frameDeltaSeconds) {
    const bool executeSingleStep = worldState.pendingSingleStepCount > 0U;
    if (worldState.isSimulationPaused && !executeSingleStep) {
        return;
    }

    // Single authoritative 1:1 physical simulation clock (no artificial speed multiplier).
    const double simulationDeltaSeconds = executeSingleStep
        ? (1.0 / 60.0)
        : std::clamp(frameDeltaSeconds, 0.001, 0.05);
    if (executeSingleStep) {
        worldState.pendingSingleStepCount -= 1U;
    }

    const auto simulationStart = std::chrono::steady_clock::now();
    simulation::planet::advancePlanetMagmaOcean(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState,
        simulationDeltaSeconds
    );
    fluid::advanceNestedFluidCascade(
        worldState.planetConfiguration,
        worldState.fluidCascade,
        simulationDeltaSeconds,
        *worldState.fluidWorkerPool
    );
    const auto simulationEnd = std::chrono::steady_clock::now();
    worldState.lastSimulationStepMilliseconds =
        std::chrono::duration<double, std::milli>(simulationEnd - simulationStart).count();

    rebuildActiveViewMesh(worldState);

    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels && worldState.cameraState.isWalkModeEnabled) {
        worldState.cameraState.surfacePositionMeters.y =
            sampleLocalSurfaceHeightUnderCamera(worldState) + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    }
}

FrameDiagnosticReport inspectSimulationWorld(
    const SimulationWorldState& worldState,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond
) noexcept {
    FrameDiagnosticReport report{};
    report.activeViewMode = worldState.activeViewMode;
    report.isSimulationPaused = worldState.isSimulationPaused;
    report.isWalkModeEnabled = worldState.cameraState.isWalkModeEnabled;
    report.frameRateFramesPerSecond = frameRateFramesPerSecond;
    report.simulationStepMilliseconds = worldState.lastSimulationStepMilliseconds;
    report.meshBuildMilliseconds = worldState.lastMeshBuildMilliseconds;
    report.renderedQuadCount = (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels)
        ? worldState.surfaceVoxelMesh.emittedQuadCount
        : worldState.orbitalGlobeMesh.emittedQuadCount;

    report.planetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.planetState
    );
    report.landedAnchor = worldState.surfaceAnchor;
    report.cascadeMaximumVolumeDrift = worldState.fluidCascade.maximumRelativeVolumeDrift;
    report.cascadeMaximumCourantNumber = worldState.fluidCascade.maximumCourantNumber;

    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels) {
        const camera::CameraRay ray = camera::computeCameraRayFromNormalizedScreen(
            worldState.cameraState,
            camera::ViewMode::SurfaceVoxels,
            viewportAspectRatio,
            0.5f,
            0.5f
        );
        report.inspectedVoxelColumn = voxel::raycastPlanetSurfaceWithCascade(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.planetState,
            worldState.surfaceAnchor,
            worldState.fluidCascade,
            ray.origin,
            ray.directionUnit,
            260000.0f
        );
        report.hasInspectedPlanetCell = true;
        report.inspectedPlanetCell = simulation::planet::samplePlanetCellByIndex(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.planetState,
            worldState.surfaceAnchor.hostingPlanetCellIndex
        );
    } else {
        const camera::CameraRay ray = camera::computeCameraRayFromNormalizedScreen(
            worldState.cameraState,
            camera::ViewMode::OrbitalGlobe,
            viewportAspectRatio,
            pointerNormalizedX,
            pointerNormalizedY
        );
        const globe::GlobeRaycastHit globeHit = globe::raycastOrbitalGlobe(
            ray.origin,
            ray.directionUnit,
            globe::orbitalGlobeRenderRadius
        );
        if (globeHit.hasValidHit) {
            report.hasInspectedPlanetCell = true;
            report.inspectedPlanetCell = simulation::planet::samplePlanetAtDirection(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.planetState,
                globeHit.unitDirection
            );
        }
    }

    return report;
}

} // namespace derivean::engine::world
