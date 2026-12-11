#pragma once

#include "SecularOverlayPaletteChecks.hpp"
#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "input/schema/DesktopViewport.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <glm/geometric.hpp>
#include <string>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement, typename ElementCenter, typename BoxesSeparated>
[[nodiscard]] inline bool verifyGenerationInspectorOverlayAndDiagnostics(
    ui::DiagnosticHud& hud, Rml::Context* context, const input::DesktopViewport& viewport, float pixelDensity,
    PlanetGenerationDiagnosticsReading& reading, SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
    engine::surfaceExplorer::SurfaceExplorer& explorer, const SDL_Event& tabKey, const SDL_Event& centerDown,
    const SDL_Event& centerUp, ElementLookup&& element, ClickElement&& clickElement, ElementCenter&& elementCenter,
    BoxesSeparated&& boxesSeparatedVertically) {
    constexpr double radiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
    reading.launchMode = PlanetLaunchMode::GenerationInspector;
    reading.sessionStage = PlanetSessionStage::GenerationInspector;
    reading.navigationOpen = true;
    reading.secularThermal = SecularThermalDiagnosticsReading{
        .meanMantlePotentialTemperatureKelvin = 1580.1,
        .meanLowerMantlePotentialTemperatureKelvin = 1625.0,
        .mantlePotentialTemperatureContrastKelvin = 221.4,
        .minimumSurfaceTemperatureKelvin = 250.0,
        .meanSurfaceTemperatureKelvin = 274.5,
        .maximumSurfaceTemperatureKelvin = 310.0,
        .meanGeothermalHeatFluxWattsPerSquareMeter = 0.0792,
        .totalGeothermalPowerWatts = 40.4e12,
        .meanMantleMeltFraction = 0.0,
        .radiogenicPowerWatts = 20.9e12,
        .coreMantleBoundaryTemperatureKelvin = 3935.8,
        .coreMantleBoundaryTotalPowerWatts = 12.2e12,
        .innerCoreRadiusMeters = 1218100.0,
        .solarConstantWattsPerSquareMeter = 1361.0,
        .rootMeanSquareMantleSpeedMetersPerSecond = 5.0e-10,
        .maximumMantleSpeedMetersPerSecond = 1.0e-9,
        .maximumMantleUpwellingVelocityMetersPerSecond = 1.4e-9,
        .maximumMantleDownwellingVelocityMetersPerSecond = 4.0e-10,
        .upwellingAreaFraction = 0.31,
        .activePlumeCount = 14U,
        .cumulativeRadiatedEnergyJoules = 1.0e32,
        .relativeEnergyBalanceResidual = 1.5e-15,
        .maximumSubstepRelativeEnergyResidual = 3.0e-15,
        .accumulatedAbsoluteRelativeEnergyResidual = 9.0e-15,
        .allSubstepsWithinEnergyTolerance = true,
        .energyBalanceWithinTolerance = true,
        .isMagmaOceanLockedUp = true,
        .magmaOceanLockupAgeYears = 0.91e6,
        .innerCoreNucleationAgeYears = 3.29e9,
        .completedSubstepCount = 1071U,
        .probedSecularCellIndex = 718U,
        .secularTotalCellCount = 2562U,
        .probedMantlePotentialTemperatureKelvin = 1584.2,
        .probedLowerMantlePotentialTemperatureKelvin = 1628.0,
        .probedGeothermalHeatFluxWattsPerSquareMeter = 0.0815,
        .probedMantleMeltFraction = 0.0,
        .probedThermalLithosphereThicknessMeters = 48200.0,
        .probedMantleDynamicViscosityPascalSeconds = 2.5e21,
        .probedMantleHorizontalSpeedMetersPerSecond = 6.0e-10,
        .probedMantleUpwellingVelocityMetersPerSecond = 8.0e-10,
    };
    hud.togglePlanetSurfaceInspector();
    hud.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.0,
                                    PlanetSessionStage::GenerationInspector, PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetGridControls(true, simulation::sphere::standardPlanetarySubdivisionLevel, 2562U, 7680U, true, true,
                                  false);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    const bool gridPanelVisible = element("planet-grid-panel")->IsVisible(true) &&
                                  element("planet-grid-summary")->GetInnerRML() == "2562 cells · 7680 edges";
    navigation.sessionStage = PlanetSessionStage::GenerationInspector;
    navigation.pickedSurfaceDirection.reset();
    const auto gridSummaryPoint = elementCenter(*element("planet-grid-summary")) / pixelDensity;
    SDL_Event gridSummaryDown{};
    gridSummaryDown.button = {.type = SDL_EVENT_MOUSE_BUTTON_DOWN,
                              .button = SDL_BUTTON_LEFT,
                              .x = gridSummaryPoint.x,
                              .y = gridSummaryPoint.y};
    SDL_Event gridSummaryUp{};
    gridSummaryUp.button = {
        .type = SDL_EVENT_MOUSE_BUTTON_UP, .button = SDL_BUTTON_LEFT, .x = gridSummaryPoint.x, .y = gridSummaryPoint.y};
    static_cast<void>(
        handleSurfaceNavigation(gridSummaryDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(gridSummaryUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool gridPanelSwallowedClick = !navigation.pickedSurfaceDirection.has_value();

    const auto fineGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, radiusMeters);
    const auto highDetailGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::highDetailPlanetarySubdivisionLevel, radiusMeters);
    auto secularSample = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}, fineGrid);
    const engine::surfaceExplorer::SurfaceRelief surfaceRelief{
        .planetaryCells = engine::surfaceExplorer::buildPlanetarySurfaceRelief(fineGrid),
    };

    auto nativeFineMap = render::world::buildPlanetSurfaceMap(
        fineGrid, secularSample, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, 1U);
    auto highDetailSecularMap = render::world::buildPlanetSurfaceMap(
        highDetailGrid, secularSample, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, 2U);
    const bool refinementPreservedRange =
        !nativeFineMap.secularLayersInterpolated && highDetailSecularMap.secularLayersInterpolated &&
        highDetailSecularMap.geothermalHeatFlux.values.size() == highDetailGrid->totalCellCount &&
        highDetailSecularMap.geothermalHeatFlux.minimum >= nativeFineMap.geothermalHeatFlux.minimum - 1.0 &&
        highDetailSecularMap.geothermalHeatFlux.maximum <= nativeFineMap.geothermalHeatFlux.maximum + 1.0 &&
        highDetailSecularMap.temperature.minimum >= nativeFineMap.temperature.minimum - 1.0 &&
        highDetailSecularMap.temperature.maximum <= nativeFineMap.temperature.maximum + 1.0;

    const auto& probedDirection = fineGrid->cellDirections[718U];
    const glm::dvec3 probeVector{probedDirection.coordinateX, probedDirection.coordinateY, probedDirection.coordinateZ};
    const simulation::astronomy::PlanetaryAstronomyState defaultAstronomy{};
    const auto probedNative = buildProbedPlanetCell(probeVector, secularSample, &surfaceRelief, {}, defaultAstronomy,
                                                    nativeFineMap.grid.get(), nativeFineMap.temperature.values);
    const auto probedHighDetail =
        buildProbedPlanetCell(probeVector, secularSample, &surfaceRelief, {}, defaultAstronomy,
                              highDetailSecularMap.grid.get(), highDetailSecularMap.temperature.values);
    const bool authoritativeTemperatureInvariant =
        probedNative.secularCellIndex == 718U && probedHighDetail.secularCellIndex == 718U &&
        probedNative.surfaceTemperatureKelvin == probedHighDetail.surfaceTemperatureKelvin &&
        probedNative.gridTotalCellCount == fineGrid->totalCellCount &&
        probedHighDetail.gridTotalCellCount == highDetailGrid->totalCellCount;

    const bool legacyControlsRemoved =
        element("overlay-cooling-relief") == nullptr && element("overlay-lid-load") == nullptr &&
        element("surface-conservation-ledger") == nullptr && element("surface-lid-load-details") == nullptr &&
        element("probe-cell-region") == nullptr && element("probe-cell-solid-depth") == nullptr &&
        element("planet-grid-level-coarse") == nullptr;

    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, nativeFineMap,
                         probedNative.gridCellIndex, true);
    context->Update();

    const bool secularLayerLegendValid =
        refinementPreservedRange && legacyControlsRemoved &&
        verifySecularOverlayAndSimulationTabHud(hud, context, *fineGrid, secularSample, nativeFineMap,
                                                highDetailSecularMap, reading, probedNative.gridCellIndex, element,
                                                clickElement);

    const bool gridHeadingSeparated =
        boxesSeparatedVertically(*element("planet-grid-panel")->GetChild(0), *element("planet-grid-summary"));
    const bool clickedHighDetailGrid = clickElement("planet-grid-level-high-detail");
    const auto gridControlAction = hud.takePlanetGridControlAction();
    const bool highDetailRequested =
        clickedHighDetailGrid && gridControlAction &&
        gridControlAction->targetSubdivisionLevel == simulation::sphere::highDetailPlanetarySubdivisionLevel;

    navigation.sessionStage = PlanetSessionStage::GenerationInspector;
    navigation.pickedSurfaceDirection.reset();
    SDL_Event vectorKey{};
    vectorKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_V};
    SDL_Event edgeKey{};
    edgeKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_B};
    const bool previousVectors = navigation.showVectorOverlay;
    const bool previousEdges = navigation.showEdgeOverlay;
    static_cast<void>(
        handleSurfaceNavigation(vectorKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(edgeKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool overlayHotkeysToggled =
        navigation.showVectorOverlay != previousVectors && navigation.showEdgeOverlay != previousEdges;
    static_cast<void>(
        handleSurfaceNavigation(centerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(centerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool pickedInInspector = navigation.pickedSurfaceDirection.has_value();
    const bool inspectorClickJump = clickElement("jump-ten-million-years");
    const auto inspectorTimeControl = hud.consumePendingTimeControl();
    static_cast<void>(
        handleSurfaceNavigation(tabKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool tabClearedStalePick = !navigation.opened && !navigation.pickedSurfaceDirection.has_value();
    reading.navigationOpen = false;
    reading.sessionStage = PlanetSessionStage::LivePlay;
    hud.publishPlanetSurfaceOverlay(false, false, false, false, false, false, 0.0, PlanetSessionStage::LivePlay,
                                    PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    return gridPanelVisible && gridPanelSwallowedClick && gridHeadingSeparated && authoritativeTemperatureInvariant &&
           secularLayerLegendValid && highDetailRequested && overlayHotkeysToggled && pickedInInspector &&
           tabClearedStalePick && !element("planet-generation-banner")->IsVisible(true) &&
           !element("reset-time")->IsVisible(true) && !element("surface-cell-probe")->IsVisible(true) &&
           element("surface-explorer-readings")->IsVisible(true) && element("probe-enter-surface") == nullptr &&
           !element("jump-hundred-years")->IsVisible(true) && !element("jump-ten-thousand-years")->IsVisible(true) &&
           !element("jump-million-years")->IsVisible(true) &&
           !element("jump-five-hundred-million-years")->IsVisible(true) && !element("jump-one-hour")->IsVisible(true) &&
           element("probe-cell-grid-index")->GetInnerRML() == "1234 / 2562 (6-gon)" &&
           element("benchmark-step-count")->GetInnerRML() == "6" && inspectorClickJump && inspectorTimeControl &&
           inspectorTimeControl->action == orbit::DesktopTimeControl::Action::Jump;
}

} // namespace derivean::application::test
