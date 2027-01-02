#include "geography/fn/GeographicCoordinates.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "mcp/fn/SurfaceMcpTools.hpp"
#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"

#include "planet/service/PlanetControl.hpp"
#include <cstdint>
#include <nlohmann/json.hpp>
#include <numbers>
#include <string>
#include <utility>

namespace derivean::application {

nlohmann::json describeSurfaceStateMcp(const PlanetControl& planet,
                                       const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    const auto& surface = planet.surfaceState();
    const auto landingAvailability = planet.surfaceLandingAvailability();
    std::size_t activeTileCount = planet.surfaceVisibleChunkCount();
    nlohmann::json data{
        {"active", surface.active},
        {"landingUnlocked", landingAvailability.unlocked},
        {"landingLockReason",
         std::string{engine::planetRun::surfaceLandingLockReasonKey(landingAvailability.lockReason)}},
        {"flatMap", surface.flatMap},
        {"flying", surface.explorer.flying},
        {"liveTimePlaying", surface.liveTimePlaying},
        {"dayNightTimeScalePreset",
         std::string{engine::liveSurfaceTime::dayNightTimeScaleIdentifier(surface.dayNightTimeScalePreset)}},
        {"dayNightTimeScaleMultiplier",
         engine::liveSurfaceTime::dayNightTimeScaleMultiplier(surface.dayNightTimeScalePreset)},
        {"flashlightMode", std::string{render::world::surfaceFlashlightModeIdentifier(surface.flashlightMode)}},
        {"altitudeMeters", surface.explorer.altitudeMeters},
        {"groundElevationMeters", surface.groundElevationMeters},
        {"cruiseMetersPerSecond", surface.cruiseMetersPerSecond},
        {"activeTileCount", activeTileCount},
        {"streamedChunkCount", activeTileCount},
        {"visibleChunkCount", activeTileCount},
        {"heightfieldChunkCount", planet.surfaceHeightfieldChunkCount()},
        {"activeVolumetricTileCount", planet.surfaceRenderStatistics().activeVolumetricTileCount},
        {"activeFluidTileCount", planet.surfaceRenderStatistics().activeFluidTileCount},
        {"activeTerrainTriangleCount", planet.surfaceRenderStatistics().activeTerrainTriangleCount},
        {"activeTerrainDrawCallCount", planet.surfaceRenderStatistics().activeTerrainDrawCallCount},
        {"lastTileBakeMilliseconds", planet.surfaceRenderStatistics().lastTileBakeMilliseconds},
        {"lastGpuEncodeMilliseconds", planet.surfaceRenderStatistics().lastGpuEncodeMilliseconds},
        {"temporalSuperResolution",
         {
             {"mode", std::string{render::temporalSuperResolution::temporalResolutionModeIdentifier(
                          planet.temporalResolutionMode())}},
             {"activeRenderScale",
              static_cast<double>(planet.surfaceRenderStatistics().temporalSuperResolution.activeRenderScale)},
             {"targetRenderScale",
              static_cast<double>(planet.surfaceRenderStatistics().temporalSuperResolution.targetRenderScale)},
             {"internalWidthPixels", planet.surfaceRenderStatistics().temporalSuperResolution.internalWidthPixels},
             {"internalHeightPixels", planet.surfaceRenderStatistics().temporalSuperResolution.internalHeightPixels},
             {"displayWidthPixels", planet.surfaceRenderStatistics().temporalSuperResolution.displayWidthPixels},
             {"displayHeightPixels", planet.surfaceRenderStatistics().temporalSuperResolution.displayHeightPixels},
             {"slidingAverageGpuMilliseconds",
              planet.surfaceRenderStatistics().temporalSuperResolution.slidingAverageGpuMilliseconds},
             {"jitterPhaseCount", planet.surfaceRenderStatistics().temporalSuperResolution.jitterPhaseCount},
             {"accumulatedFrameCount", planet.surfaceRenderStatistics().temporalSuperResolution.accumulatedFrameCount},
             {"textureAllocationCount",
              planet.surfaceRenderStatistics().temporalSuperResolution.textureAllocationCount},
             {"historyValid", planet.surfaceRenderStatistics().temporalSuperResolution.historyValid},
         }},
    };
    if (!landingAvailability.unlocked) {
        data["landingLockedMessage"] = engine::planetRun::formatSurfaceLandingLockedMessage(landingAvailability);
    }
    if (surface.active && snapshot) {
        const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
        const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(surface.explorer, radiusMeters);
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        const auto view =
            engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, radiusMeters, surface.relief.get());
        if (activeTileCount == 0U && surface.relief != nullptr) {
            activeTileCount = render::gpuMeshlets::gpuTerrainMeshletTotalCount;
            data["activeTileCount"] = activeTileCount;
            data["streamedChunkCount"] = activeTileCount;
        }
        const auto lookWorld = engine::surfaceExplorer::surfaceDirectionToWorld(surface.explorer, view.look);
        data["latitudeDegrees"] = geographic.latitudeDegrees;
        data["longitudeDegrees"] = geographic.longitudeDegrees;
        data["yawRadians"] = surface.explorer.yawRadians;
        data["pitchRadians"] = surface.explorer.pitchRadians;
        data["chartYawRadians"] = engine::surfaceExplorer::surfaceChartYawRadians(surface.explorer);
        data["chartMeters"] = {surface.explorer.chartMeters.x, surface.explorer.chartMeters.y};
        data["surfaceGridOriginCells"] = {surface.explorer.surfaceGridOriginCells.x,
                                          surface.explorer.surfaceGridOriginCells.y};
        data["unitDirection"] = {direction.x, direction.y, direction.z};
        data["lookDirectionUnit"] = {lookWorld.x, lookWorld.y, lookWorld.z};
        const std::uint64_t astronomySeed =
            snapshot->planetSeed != 0U ? snapshot->planetSeed : planet.read().configuration.seed;
        const auto sampleTime = snapshot->sample ? snapshot->sample->time : simulation::time::SampleTime{};
        const auto sky = engine::surfaceSession::evaluatePlanetSkyAstronomy(sampleTime, surface.active,
                                                                            surface.localElapsedSeconds, astronomySeed);
        const auto observerPositionMeters = engine::surfaceSession::computeSurfaceObserverPositionMeters(
            surface.explorer, view.eyeMeters, radiusMeters);
        const auto moon = simulation::astronomy::observeMoon(sky, observerPositionMeters);
        data["sunDirectionUnit"] = {sky.planet.sunDirectionUnit.coordinateX, sky.planet.sunDirectionUnit.coordinateY,
                                    sky.planet.sunDirectionUnit.coordinateZ};
        data["moonDirectionUnit"] = {moon.directionUnit.coordinateX, moon.directionUnit.coordinateY,
                                     moon.directionUnit.coordinateZ};
        data["localElapsedSeconds"] = surface.localElapsedSeconds;
        data["localSurfacePhysicsElapsedSeconds"] = surface.localSurfacePhysicsElapsedSeconds;
        data["surfaceSkinTemperatureKelvin"] = surface.surfaceSkinTemperatureKelvin;
        data["surfaceLiquidMassFraction"] = surface.surfaceLiquidMassFraction;
        data["surfaceWaterDepthMeters"] = surface.surfaceWaterDepthMeters;
        data["surfaceSeaIceFraction"] = surface.surfaceSeaIceFraction;
        if (surface.thermalCycleActive) {
            constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
            const auto& cycle = surface.thermalCycle;
            data["surfaceThermalCycle"] = {
                {"annualMeanSurfaceTemperatureKelvin", cycle.annualMeanSurfaceTemperatureKelvin},
                {"seasonalTemperatureOffsetKelvin", cycle.seasonalTemperatureOffsetKelvin},
                {"diurnalTemperatureOffsetKelvin", cycle.diurnalTemperatureOffsetKelvin},
                {"eclipseTemperatureOffsetKelvin", cycle.eclipseTemperatureOffsetKelvin},
                {"dailyMeanSurfaceTemperatureKelvin", cycle.dailyMeanSurfaceTemperatureKelvin},
                {"diurnalTemperatureRangeKelvin", cycle.diurnalTemperatureRangeKelvin},
                {"seasonalPhaseLagDays", cycle.seasonalPhaseLagDays},
                {"diurnalPhaseLagHours", cycle.diurnalPhaseLagHours},
                {"solarDeclinationDegrees", cycle.solarDeclinationRadians * degreesPerRadian},
                {"localSolarElevationDegrees", cycle.localSolarElevationRadians * degreesPerRadian},
                {"cloudCoverFraction", cycle.cloudCoverFraction},
                {"terrestrialThermalExposureFraction", cycle.terrestrialThermalExposureFraction},
                {"precipitationSolidFraction", cycle.precipitationSolidFraction},
                {"surfaceFrostPotential", cycle.surfaceFrostPotential},
                {"seasonalFreezingElevationShiftMeters", cycle.seasonalFreezingElevationShiftMeters},
                {"seasonalSurfaceFluidFreezeFraction", cycle.seasonalSurfaceFluidFreezeFraction},
                {"surfaceCryosphereMeltPotential", cycle.surfaceCryosphereMeltPotential},
            };
        }
        data["hasActiveSurfaceFlow"] = surface.hasActiveSurfaceFlow;
        data["dynamicVoxelCount"] = surface.dynamicVoxels ? surface.dynamicVoxels->size() : 0U;
        data["volumetricPlumeCount"] = surface.activeVolumetricPlumeCount;
        data["activeSeismicWaveCount"] = surface.activeSeismicWaveCount;
        data["activeFissureCount"] = surface.activeFissureCount;
        data["activeRockfallBoulderCount"] = surface.activeRockfallBoulderCount;
        data["seismicPeakGroundAccelerationMetersPerSecondSquared"] =
            surface.seismicPeakGroundAccelerationMetersPerSecondSquared;
        data["latestSeismicMagnitude"] = surface.latestSeismicMagnitude;
        if (surface.activeInboundBolide) {
            data["inboundBolideRemainingSeconds"] = surface.activeInboundBolide->remainingSeconds;
            data["inboundBolideDistanceMeters"] = surface.activeInboundBolide->surfaceDistanceMeters;
        }
        if (surface.nearestActiveFault && surface.nearestActiveFault->foundActiveFault) {
            const auto& fault = *surface.nearestActiveFault;
            nlohmann::json faultObject{
                {"latitudeDegrees", fault.latitudeDegrees},
                {"longitudeDegrees", fault.longitudeDegrees},
                {"unitDirection", {fault.unitDirection.x, fault.unitDirection.y, fault.unitDirection.z}},
                {"greatCircleDistanceMeters", fault.greatCircleDistanceMeters},
                {"strainRatePerSecond", fault.strainRatePerSecond},
                {"plasticDamage", fault.plasticDamage},
                {"hasUpcomingNaturalQuake", fault.hasUpcomingNaturalQuake},
            };
            if (fault.hasUpcomingNaturalQuake) {
                faultObject["nextNaturalQuakeEtaSeconds"] = fault.nextNaturalQuakeEtaSeconds;
                faultObject["nextNaturalQuakeMomentMagnitude"] = fault.nextNaturalQuakeMomentMagnitude;
            }
            data["nearestActiveFault"] = std::move(faultObject);
        }
    }
    return data;
}

} // namespace derivean::application
