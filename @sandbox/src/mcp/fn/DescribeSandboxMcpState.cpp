#include "mcp/fn/DescribeSandboxMcpState.hpp"

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "scene/schema/SandboxEclipseMode.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"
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

nlohmann::json describeSandboxChecklist(const SandboxWorldController& world) {
    const auto& checklistState = world.checklistState();
    const SandboxChecklistProgressSummary progress = checklistState.summarizeProgress();
    const auto& activeItem = lookupSandboxChecklistItem(checklistState.activeItemIndex);
    nlohmann::json items = nlohmann::json::array();
    for (std::size_t itemIndex = 0U; itemIndex < sandboxChecklistItemCount; ++itemIndex) {
        const auto& item = sandboxChecklistCatalog[itemIndex];
        nlohmann::json variants = nlohmann::json::array();
        for (const auto& variant : item.variants) {
            variants.push_back({
                {"identifier", variant.identifier},
                {"label", variant.label},
            });
        }
        items.push_back({
            {"index", itemIndex},
            {"identifier", item.identifier},
            {"displayName", item.displayName},
            {"watchHint", item.watchHint},
            {"issueTags", item.issueTags},
            {"showcaseSceneIdentifier", item.showcaseSceneIdentifier},
            {"status", sandboxChecklistStatusIdentifier(checklistState.statusAt(itemIndex))},
            {"variants", std::move(variants)},
        });
    }
    const std::string_view activeVariantIdentifier =
        checklistState.activeVariantIndex < activeItem.variants.size()
            ? activeItem.variants[checklistState.activeVariantIndex].identifier
            : std::string_view{"default"};
    return {
        {"checklistSceneActive", checklistState.checklistSceneActive},
        {"activeItemIdentifier", activeItem.identifier},
        {"activeVariantIdentifier", activeVariantIdentifier},
        {"passedCount", progress.passedCount},
        {"failedCount", progress.failedCount},
        {"pendingCount", progress.pendingCount},
        {"totalCount", progress.totalCount},
        {"lastBugScreenshotPath", checklistState.lastBugScreenshotPath},
        {"lastBugReportText", checklistState.lastBugReportText},
        {"items", std::move(items)},
    };
}

nlohmann::json describeSandboxState(const SandboxMcpTools& tools) {
    const SandboxWorldController& world = tools.world;
    const auto& configuration = world.configuration();
    const bool ready = world.isInitialized();
    const std::uint32_t columnCount =
        (ready && world.snapshot()->columns() != nullptr) ? world.snapshot()->columns()->columnCount() : 0U;
    const auto displayColorSpace =
        tools.displayColorSpace ? tools.displayColorSpace() : render::device::SwapchainColorSpaceConfiguration{};
    const auto& checklistState = world.checklistState();
    const SandboxChecklistProgressSummary progress = checklistState.summarizeProgress();
    const auto& activeChecklistItem = lookupSandboxChecklistItem(checklistState.activeItemIndex);
    const std::string_view activeChecklistVariant =
        checklistState.activeVariantIndex < activeChecklistItem.variants.size()
            ? activeChecklistItem.variants[checklistState.activeVariantIndex].identifier
            : std::string_view{"default"};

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
        {"volumetricFogDensityMultiplier", world.volumetricFogDensityMultiplier()},
        {"eclipseMode", sandboxEclipseModeIdentifier(world.activeEclipseMode())},
        {"sidebarVisible", tools.isSidebarVisible ? tools.isSidebarVisible() : false},
        {"activeDrawerTab", sandboxDrawerTabIdentifier(tools.activeDrawerTab ? tools.activeDrawerTab()
                                                                             : SandboxDrawerTab::ShowcaseIslands)},
        {"clayGeometryMode", world.clayGeometryMode()},
        {"displayOutput",
         {
             {"mode", render::device::displayOutputModeIdentifier(displayColorSpace.activeOutputMode)},
             {"preference", render::device::highDynamicRangePreferenceIdentifier(displayColorSpace.preference)},
             {"headroom", displayColorSpace.displayHdrHeadroom},
             {"peakLuminanceNits", displayColorSpace.displayPeakLuminanceNits},
         }},
        {"checklist",
         {
             {"active", checklistState.checklistSceneActive},
             {"activeItemIdentifier", activeChecklistItem.identifier},
             {"activeVariantIdentifier", activeChecklistVariant},
             {"passedCount", progress.passedCount},
             {"failedCount", progress.failedCount},
             {"pendingCount", progress.pendingCount},
             {"totalCount", progress.totalCount},
         }},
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
