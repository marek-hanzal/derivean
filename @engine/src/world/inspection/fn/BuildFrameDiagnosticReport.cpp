#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "globe/type/GlobeRaycastHit.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "horizon/fn/InspectPlanetaryHorizon.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

FrameDiagnosticReport buildFrameDiagnosticReport(
    const SimulationWorldState& worldState,
    const gpu::GpuSurfaceProbeResult& probeResult,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond,
    double framePreparationAndSubmissionMilliseconds,
    const globe::GlobeRaycastHit& orbitalGlobeHit
) noexcept {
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
    report.framePreparationAndSubmissionMilliseconds = framePreparationAndSubmissionMilliseconds;
    report.gpuPlanetCellCount = worldState.planetGrid.totalCellCount;
    report.gpuSurfaceCellCount = gpu::gpuSurfaceTotalCellCount;
    report.performanceCoreWorkerCount =
        worldState.performanceThreadPool ? worldState.performanceThreadPool->workerCount() : 0U;
    report.efficiencyCoreWorkerCount =
        worldState.efficiencyThreadPool ? worldState.efficiencyThreadPool->workerCount() : 0U;

    report.worldElapsedSimulationClock = readWorldSimulationClock(worldState);
    report.worldCompletedSimulationSteps = worldState.completedSimulationSteps;
    report.planetDiagnostics = worldState.latestPlanetDiagnostics;
    report.landedAnchor = worldState.surfaceAnchor;

    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels) {
        const auto& playerPositionMeters = worldState.cameraState.surfacePositionMeters;
        if (!report.isLandingTransitionInProgress) {
            const auto playerDirection = voxel::convertLocalOffsetToPlanetDirection(
                worldState.surfaceAnchor, playerPositionMeters.x, -playerPositionMeters.z
            );
            report.playerLongitudeDegrees =
                simulation::sphere::computeGeographicCoordinatesDegrees(playerDirection).longitudeDegrees;
            report.worldElapsedMeanSolarDays = simulation::astronomy::evaluatePlanetaryAstronomy(
                worldState.planetConfiguration.astronomyConfiguration, report.worldElapsedSimulationClock
            ).elapsedMeanSolarDays;
        }

        const double cameraHeightMeters = static_cast<double>(playerPositionMeters.y);
        const bool localDomainsVisible = gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(cameraHeightMeters);
        const bool hasValidCurrentGenerationCrosshairSample =
            probeResult.hasCrosshairRaySample &&
            (!probeResult.hasRayMetadata ||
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
            sample.viscosityPascalSeconds = static_cast<double>(probeResult.hitViscosityPascalSeconds);
            sample.flowEastMetersPerSecond = velocityEast;
            sample.flowNorthMetersPerSecond = velocityNorth;
            sample.flowSpeedMetersPerSecond = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
            if (std::isfinite(probeResult.depthRateMetersPerSecond)) {
                sample.depthRateMetersPerSecond = static_cast<double>(probeResult.depthRateMetersPerSecond);
            }
            if (std::isfinite(probeResult.temperatureRateKelvinPerSecond)) {
                sample.temperatureRateKelvinPerSecond = static_cast<double>(probeResult.temperatureRateKelvinPerSecond);
            }
            report.inspectedVoxelColumn = sample;
        } else if (!localDomainsVisible || hasValidCurrentGenerationCrosshairSample) {
            report.inspectedVoxelColumn = inspectPlanetaryHorizon(
                worldState, probeResult, viewportAspectRatio, localDomainsVisible
            );
        }

        auto& inspectedColumn = report.inspectedVoxelColumn;
        if (inspectedColumn.hasValidHit && worldState.planetConfiguration.enableRadiativeCoolingToSpace) {
            const auto materialProperties = simulation::material::getMaterialProperties(inspectedColumn.materialIdentifier);
            inspectedColumn.outgoingLongwaveFluxWattsPerSquareMeter =
                simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                    materialProperties.thermalEmissivity,
                    inspectedColumn.temperatureKelvin,
                    worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
                );
        }
    } else {
        auto globeHit = orbitalGlobeHit;
        if (worldState.cameraState.orbitalFlatMapEnabled) {
            globeHit = globe::raycastOrbitalFlatMap(
                pointerNormalizedX,
                pointerNormalizedY,
                viewportAspectRatio,
                worldState.cameraState.orbitalFlatCenterLonRadians,
                worldState.cameraState.orbitalFlatCenterLatRadians,
                worldState.cameraState.orbitalFlatZoom
            );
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
