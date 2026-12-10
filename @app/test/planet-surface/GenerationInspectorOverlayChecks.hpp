#pragma once

#include "SecularOverlayPaletteChecks.hpp"
#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/BuildProjectedPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <string>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement, typename ElementCenter, typename BoxesSeparated>
[[nodiscard]] inline bool verifyGenerationInspectorOverlayAndDiagnostics(
    ui::DiagnosticHud& hud, Rml::Context* context, const input::DesktopViewport& viewport, float pixelDensity,
    PlanetGenerationDiagnosticsReading& reading, SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
    engine::surfaceExplorer::SurfaceExplorer& explorer, const SDL_Event& tabKey, const SDL_Event& centerDown,
    const SDL_Event& centerUp, ElementLookup&& element, ClickElement&& clickElement, ElementCenter&& elementCenter,
    BoxesSeparated&& boxesSeparatedVertically) {
    constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;
    reading.launchMode = PlanetLaunchMode::GenerationInspector;
    reading.sessionStage = PlanetSessionStage::GenerationInspector;
    reading.navigationOpen = true;
    reading.conservationLedger = {
        .radiatedEnergyJoules = 1.0e32,
        .absorbedSolarEnergyJoules = 2.5e31,
        .storedEnergyLossJoules = 7.5e31,
        .energyBalanceResidualJoules = 0.0,
        .relativeEnergyBalanceResidual = 0.0,
        .minimumSurfaceTemperatureKelvin = 270.0,
        .maximumSurfaceTemperatureKelvin = 310.0,
        .areaWeightedMeanSurfaceTemperatureKelvin = 288.5,
        .solidLidVolumeChangeCubicMeters = -1.2e16,
        .energyBalanceWithinTolerance = true,
    };
    reading.secularThermal = SecularThermalDiagnosticsReading{
        .meanMantlePotentialTemperatureKelvin = 1580.1,
        .meanLowerMantlePotentialTemperatureKelvin = 1625.0,
        .mantlePotentialTemperatureContrastKelvin = 221.4,
        .meanSurfaceTemperatureKelvin = 274.5,
        .meanGeothermalHeatFluxWattsPerSquareMeter = 0.0792,
        .totalGeothermalPowerWatts = 40.4e12,
        .meanMantleMeltFraction = 0.0,
        .radiogenicPowerWatts = 21.2e12,
        .coreMantleBoundaryTemperatureKelvin = 3935.8,
        .coreMantleBoundaryTotalPowerWatts = 12.2e12,
        .innerCoreRadiusMeters = 1218100.0,
        .solarConstantWattsPerSquareMeter = 1352.9,
        .rootMeanSquareMantleSpeedMetersPerSecond = 5.0e-10,
        .maximumMantleSpeedMetersPerSecond = 1.0e-9,
        .maximumMantleUpwellingVelocityMetersPerSecond = 1.4e-9,
        .maximumMantleDownwellingVelocityMetersPerSecond = 4.0e-10,
        .upwellingAreaFraction = 0.31,
        .activePlumeCount = 14U,
        .relativeEnergyBalanceResidual = 1.5e-15,
        .energyBalanceWithinTolerance = true,
        .isMagmaOceanLockedUp = true,
        .magmaOceanLockupAgeYears = 0.91e6,
        .innerCoreNucleationAgeYears = 3.29e9,
        .completedSubstepCount = 1071U,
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

    const auto baseCooling = simulation::postImpact::evaluatePostImpactPlanetCooling(0.0);
    if (!baseCooling) {
        return false;
    }
    auto loadedCooling = *baseCooling;
    const auto& coarseGrid = simulation::postImpact::postImpactPlanetGrid();
    loadedCooling.lidBoundaryLoads[0] = {2.0, 0.0, 6.0e6, 12.0e6, 210.0};
    const auto loadedRelief = engine::surfaceExplorer::buildRegionalSurfaceRelief(loadedCooling, radiusMeters);
    const auto fineGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, radiusMeters);
    auto projectedFineMap = render::world::buildProjectedPlanetSurfaceMap(fineGrid, loadedCooling, loadedRelief, 1U);
    auto secularSample = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}, fineGrid);
    render::world::attachSecularThermalLayers(
        secularSample, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, projectedFineMap);
    const auto highDetailGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::highDetailPlanetarySubdivisionLevel, radiusMeters);
    auto highDetailSecularMap =
        render::world::buildProjectedPlanetSurfaceMap(highDetailGrid, loadedCooling, loadedRelief, 2U);
    render::world::attachSecularThermalLayers(
        secularSample, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, highDetailSecularMap);
    const bool refinementPreservedRange =
        highDetailSecularMap.geothermalHeatFlux.values.size() == highDetailGrid->totalCellCount &&
        highDetailSecularMap.geothermalHeatFlux.minimum >= projectedFineMap.geothermalHeatFlux.minimum - 1.0 &&
        highDetailSecularMap.geothermalHeatFlux.maximum <= projectedFineMap.geothermalHeatFlux.maximum + 1.0;

    const std::size_t loadedCoarseRegion = coarseGrid.edges[0].firstCellIndex;
    const auto& loadedDirection = coarseGrid.cellDirections[loadedCoarseRegion];
    const glm::dvec3 probeVector{loadedDirection.coordinateX, loadedDirection.coordinateY, loadedDirection.coordinateZ};
    const simulation::astronomy::PlanetaryAstronomyState defaultAstronomy{};
    const auto probedCoarse =
        buildProbedPlanetCell(probeVector, loadedCooling, loadedRelief, {}, defaultAstronomy, radiusMeters);
    const auto probedFine =
        buildProbedPlanetCell(probeVector, loadedCooling, loadedRelief, {}, defaultAstronomy, radiusMeters,
                              projectedFineMap.grid.get(), projectedFineMap.temperature.values);
    const bool authoritativeTemperatureInvariant =
        probedCoarse.regionIndex == probedFine.regionIndex &&
        probedCoarse.surfaceTemperatureKelvin == probedFine.surfaceTemperatureKelvin &&
        probedFine.gridTotalCellCount == fineGrid->totalCellCount;

    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::LidLoad, projectedFineMap,
                         probedFine.gridCellIndex, probedFine.regionIndex, true);
    context->Update();
    auto* lidReadings = element("surface-lid-load-readings");
    const bool lidLoadTwoColumnCompact =
        lidReadings && lidReadings->GetNumChildren() >= 2 &&
        std::abs(lidReadings->GetChild(0)->GetAbsoluteOffset(Rml::BoxArea::Border).y -
                 lidReadings->GetChild(1)->GetAbsoluteOffset(Rml::BoxArea::Border).y) <= 2.0f &&
        lidReadings->GetChild(1)->GetAbsoluteOffset(Rml::BoxArea::Border).x >
            lidReadings->GetChild(0)->GetAbsoluteOffset(Rml::BoxArea::Border).x;
    const bool projectedLidLoadDetailsVisible =
        lidReadings && lidReadings->IsVisible(true) && lidLoadTwoColumnCompact &&
        element("surface-lid-load-heading")->GetInnerRML().find("Strongest border") != std::string::npos;

    const bool secularOverlayClicked = clickElement("overlay-geothermal-heat-flux");
    const auto secularOverlaySelected = hud.consumePendingOrbitalDiagnosticOverlayMode();
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, projectedFineMap,
                         probedFine.gridCellIndex, probedFine.regionIndex, true);
    context->Update();
    const bool locationOnlyShowsProbeOnGlobe =
        element("surface-cell-probe")->IsVisible(true) && !element("surface-explorer-readings")->IsVisible(true) &&
        element("surface-map-scale-title")->GetInnerRML() == "Geothermal heat flux" &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Thermal gradient [V]" &&
        element("probe-cell-mantle-temperature")->GetInnerRML() == "1584.2 K" &&
        element("probe-cell-mantle-flow")->GetInnerRML().find("cm/yr") != std::string::npos &&
        element("probe-cell-mantle-viscosity")->GetInnerRML().find("Pa·s") != std::string::npos;

    const bool convectionOverlayClicked = clickElement("overlay-mantle-convection");
    const auto convectionOverlaySelected = hud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(
        engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, projectedFineMap);
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, projectedFineMap,
                         probedFine.gridCellIndex, probedFine.regionIndex, true);
    context->Update();
    const bool paletteAndVectorsValid =
        verifyConvectionPaletteVectorsAndZeroBoundary(*fineGrid, projectedFineMap, element("surface-map-ramp"));
    const bool exactHereLabel =
        !projectedFineMap.secularLayersInterpolated && element("surface-map-here")->GetInnerRML().find("Here ") == 0U;
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, highDetailSecularMap, 0U,
                         probedFine.regionIndex, true);
    context->Update();
    const bool interpolatedHereLabel = highDetailSecularMap.secularLayersInterpolated &&
                                       element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;
    const bool convectionOverlayValid =
        convectionOverlayClicked &&
        convectionOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection &&
        element("surface-map-scale-title")->GetInnerRML() == "Mantle upwelling / downwelling" && exactHereLabel &&
        interpolatedHereLabel && element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle flow [V]" &&
        paletteAndVectorsValid;

    const bool simulationTabClicked = clickElement("surface-inspect-simulation");
    context->Update();
    const bool secularLayerLegendValid =
        secularOverlayClicked && refinementPreservedRange && locationOnlyShowsProbeOnGlobe && convectionOverlayValid &&
        simulationTabClicked &&
        secularOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux &&
        element("surface-secular-thermal")->IsVisible(true) &&
        element("surface-conservation-ledger")->IsVisible(true) &&
        element("secular-mantle-temperature")->GetInnerRML() == "1580.1 K" &&
        element("secular-lower-mantle-contrast")->GetInnerRML() == "1625.0 K · Δ221.4 K" &&
        element("secular-mantle-convection")->GetInnerRML().find("· 14") != std::string::npos;
    const bool backToLocationTab = clickElement("surface-inspect-location");
    context->Update();

    const bool coarseButtonRemoved = element("planet-grid-level-coarse") == nullptr;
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
    return gridPanelVisible && gridPanelSwallowedClick && coarseButtonRemoved && gridHeadingSeparated &&
           backToLocationTab && authoritativeTemperatureInvariant && projectedLidLoadDetailsVisible &&
           secularLayerLegendValid && highDetailRequested && overlayHotkeysToggled && pickedInInspector &&
           tabClearedStalePick && !element("planet-generation-banner")->IsVisible(true) &&
           !element("surface-cell-probe")->IsVisible(true) && element("surface-explorer-readings")->IsVisible(true) &&
           element("probe-enter-surface") == nullptr && element("jump-hundred-years")->IsVisible(true) &&
           element("jump-ten-thousand-years")->IsVisible(true) && element("jump-million-years")->IsVisible(true) &&
           element("jump-five-hundred-million-years")->IsVisible(true) && !element("jump-one-hour")->IsVisible(true) &&
           element("probe-cell-grid-index")->GetInnerRML() == "1234 / 2562 (6-gon)" &&
           element("probe-cell-region")->GetInnerRML() == "7" &&
           element("benchmark-step-count")->GetInnerRML() == "6" && inspectorClickJump && inspectorTimeControl &&
           inspectorTimeControl->action == orbit::DesktopTimeControl::Action::Jump;
}

} // namespace derivean::application::test
