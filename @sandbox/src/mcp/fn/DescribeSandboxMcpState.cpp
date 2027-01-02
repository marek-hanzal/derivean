#include "mcp/fn/DescribeSandboxMcpState.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"

#include <nlohmann/json.hpp>
#include <numbers>
#include <string>

namespace derivean::sandbox {

nlohmann::json describeSandboxSceneDescriptor(const SandboxSceneDescriptor& descriptor) {
    return {
        {"identifier", descriptor.identifier},
        {"displayName", descriptor.displayName},
        {"subtitle", descriptor.subtitle},
        {"category", descriptor.category},
        {"archetype", engine::terrainArchetypes::archetypeIdentifierStableKey(descriptor.archetype)},
        {"latitudeDegrees", descriptor.latitudeDegrees},
        {"longitudeDegrees", descriptor.longitudeDegrees},
        {"defaultFlying", descriptor.defaultFlying},
        {"defaultAltitudeMeters", descriptor.defaultAltitudeMeters},
        {"defaultLightingPreset", sandboxLightingPresetIdentifier(descriptor.defaultLightingPreset)},
    };
}

nlohmann::json describeSandboxSceneList(const SandboxWorldController& world) {
    nlohmann::json entries = nlohmann::json::array();
    for (const auto& descriptor : sandboxSceneCatalog) {
        entries.push_back(describeSandboxSceneDescriptor(descriptor));
    }
    return {
        {"activeSceneIdentifier", world.activeSceneDescriptor().identifier},
        {"sceneCount", sandboxSceneCount},
        {"scenes", std::move(entries)},
    };
}

nlohmann::json describeSandboxState(const SandboxMcpTools& tools) {
    const SandboxWorldController& world = tools.world;
    const auto& configuration = world.configuration();
    const bool ready = world.isInitialized();
    const std::uint32_t columnCount =
        (ready && world.snapshot()->columns() != nullptr) ? world.snapshot()->columns()->columnCount() : 0U;

    nlohmann::json payload{
        {"application", "derivean-sandbox"},
        {"headless", tools.headless},
        {"worldAvailable", ready},
        {"seed", std::to_string(configuration.seed)},
        {"surfaceRefinements", configuration.surfaceRefinements},
        {"voronoiColumnCount", columnCount},
        {"activeScene", describeSandboxSceneDescriptor(world.activeSceneDescriptor())},
        {"lightingPreset", sandboxLightingPresetIdentifier(world.activeLightingPreset())},
        {"weatherPreset", sandboxWeatherPresetIdentifier(world.activeWeatherPreset())},
        {"sidebarVisible", tools.isSidebarVisible ? tools.isSidebarVisible() : false},
        {"clayGeometryMode", world.clayGeometryMode()},
    };

    if (!ready) {
        payload["surface"] = {{"active", false}};
        return payload;
    }

    const double radiusMeters = world.planetRadiusMeters();
    const auto& explorer = world.explorer();
    const glm::dvec3 unitDirection = engine::surfaceExplorer::surfaceExplorerDirection(explorer, radiusMeters);
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({unitDirection.x, unitDirection.y, unitDirection.z});
    const auto explorerView =
        engine::surfaceExplorer::readSurfaceExplorerView(explorer, radiusMeters, world.relief().get());
    const glm::dvec3 lookWorld = engine::surfaceExplorer::surfaceDirectionToWorld(explorer, explorerView.look);
    const std::uint64_t astronomySeed =
        world.snapshot()->planetSeed != 0U ? world.snapshot()->planetSeed : configuration.seed;
    const auto astronomy = engine::surfaceSession::evaluatePlanetSkyAstronomy(
        world.snapshot()->sample->time, true, world.localElapsedSeconds(), astronomySeed);
    const auto& statistics = world.renderStatistics();

    payload["surface"] = {
        {"active", true},
        {"flying", explorer.flying},
        {"altitudeMeters", explorer.altitudeMeters},
        {"groundElevationMeters", world.groundElevationMeters()},
        {"cruiseMetersPerSecond", world.cruiseMetersPerSecond()},
        {"latitudeDegrees", geographic.latitudeDegrees},
        {"longitudeDegrees", geographic.longitudeDegrees},
        {"yawRadians", explorer.yawRadians},
        {"pitchRadians", explorer.pitchRadians},
        {"unitDirection", {unitDirection.x, unitDirection.y, unitDirection.z}},
        {"lookDirectionUnit", {lookWorld.x, lookWorld.y, lookWorld.z}},
        {"sunDirectionUnit",
         {astronomy.planet.sunDirectionUnit.coordinateX, astronomy.planet.sunDirectionUnit.coordinateY,
          astronomy.planet.sunDirectionUnit.coordinateZ}},
        {"solarElevationDegrees", world.solarElevationDegrees()},
        {"flashlightMode", std::string{render::world::surfaceFlashlightModeIdentifier(world.flashlightMode())}},
        {"clayGeometryMode", world.clayGeometryMode()},
        {"liveTimePlaying", world.liveTimePlaying()},
        {"localElapsedSeconds", world.localElapsedSeconds()},
        {"surfaceSkinTemperatureKelvin", world.surfaceSkinTemperatureKelvin()},
        {"surfaceWaterDepthMeters", world.surfaceWaterDepthMeters()},
        {"surfaceSeaIceFraction", world.surfaceSeaIceFraction()},
        {"activeTileCount", statistics.visibleChunkCount},
        {"activeVolumetricTileCount", statistics.activeVolumetricTileCount},
        {"activeFluidTileCount", statistics.activeFluidTileCount},
        {"activeTerrainTriangleCount", statistics.activeTerrainTriangleCount},
        {"activeTerrainDrawCallCount", statistics.activeTerrainDrawCallCount},
    };
    if (world.thermalCycleActive()) {
        const auto& thermalCycle = world.thermalCycle();
        payload["surface"]["surfaceThermalCycle"] = {
            {"annualMeanSurfaceTemperatureKelvin", thermalCycle.annualMeanSurfaceTemperatureKelvin},
            {"seasonalTemperatureOffsetKelvin", thermalCycle.seasonalTemperatureOffsetKelvin},
            {"diurnalTemperatureOffsetKelvin", thermalCycle.diurnalTemperatureOffsetKelvin},
            {"diurnalTemperatureRangeKelvin", thermalCycle.diurnalTemperatureRangeKelvin},
            {"solarDeclinationDegrees", thermalCycle.solarDeclinationRadians * (180.0 / std::numbers::pi)},
            {"precipitationSolidFraction", thermalCycle.precipitationSolidFraction},
            {"surfaceFrostPotential", thermalCycle.surfaceFrostPotential},
        };
    }
    return payload;
}

} // namespace derivean::sandbox
