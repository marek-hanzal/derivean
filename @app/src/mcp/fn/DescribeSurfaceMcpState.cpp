#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "mcp/fn/SurfaceMcpTools.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "terrain-tile-manager/fn/PlanCdlodTerrainQuadtree.hpp"

#include <cstdint>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/trigonometric.hpp>
#include <string>
#include <utility>
#include <vector>

namespace derivean::application {

nlohmann::json describeSurfaceStateMcp(const PlanetControl& planet,
                                       const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    const auto& surface = planet.surfaceState();
    std::size_t activeTileCount = planet.surfaceVisibleChunkCount();
    nlohmann::json data{
        {"active", surface.active},
        {"flatMap", surface.flatMap},
        {"flying", surface.explorer.flying},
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
    };
    if (surface.active && snapshot) {
        const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
        const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(surface.explorer, radiusMeters);
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        const auto view =
            engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, radiusMeters, surface.relief.get());
        if (activeTileCount == 0U && surface.relief != nullptr) {
            const float farPlaneMeters =
                4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
            const glm::mat4 projection =
                engine::camera::computeReversedZProjectionMatrix(glm::radians(60.0f), 1.6f, 0.06f, farPlaneMeters);
            const render::world::PlanetSurfaceUniforms queryUniforms{
                .viewProjection =
                    projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(view.radialUp)),
                .eyeMetersAndRadius = {glm::vec3(view.eyeMeters), static_cast<float>(radiusMeters)},
                .localSunAndCellsPerSide = {glm::vec3{0.0f, 1.0f, 0.0f}, 64.0f},
            };
            const render::terrainTileManager::TerrainTileCpuCacheMap emptyTileCache{};
            render::terrainTileManager::CdlodQuadtreeHysteresisState queryHysteresis{};
            std::vector<render::terrainTileManager::DesiredTerrainTile> desiredCameraTiles;
            std::vector<render::terrainTileManager::DesiredTerrainTile> desiredShadowOnlyTiles;
            render::terrainTileManager::planCdlodTerrainQuadtree(surface.explorer, *surface.relief, radiusMeters,
                                                                 queryUniforms, emptyTileCache, queryHysteresis,
                                                                 desiredCameraTiles, desiredShadowOnlyTiles);
            activeTileCount = desiredCameraTiles.size();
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
        data["surfaceSkinTemperatureKelvin"] = surface.surfaceSkinTemperatureKelvin;
        data["surfaceLiquidMassFraction"] = surface.surfaceLiquidMassFraction;
        data["surfaceWaterDepthMeters"] = surface.surfaceWaterDepthMeters;
        data["surfaceSeaIceFraction"] = surface.surfaceSeaIceFraction;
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
