#pragma once

#include "HydrostaticInspectorChecks.hpp"
#include "MantleInspectorChecks.hpp"
#include "ReferenceLayerChecks.hpp"
#include "SupportInspectorChecks.hpp"
#include "SurfaceHeightInspectorChecks.hpp"
#include "input/schema/DesktopViewport.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet/fn/PlanetState.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <RmlUi/Core/Core.h>
#include <cmath>
#include <format>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement, typename ElementCenter, typename BoxesSeparated>
[[nodiscard]] inline bool verifyGenerationInspectorOverlayAndDiagnostics(
    ui::DiagnosticHud& hud, Rml::Context* context, const input::DesktopViewport& viewport, float pixelDensity,
    PlanetGenerationDiagnosticsReading& reading, SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
    engine::surfaceExplorer::SurfaceExplorer& explorer, const SDL_Event& tabKey, const SDL_Event& centerDown,
    const SDL_Event& centerUp, ElementLookup&& element, ClickElement&& clickElement, ElementCenter&& elementCenter,
    BoxesSeparated&& boxesSeparatedVertically) {
    const auto planet = simulation::planet::initializePlanet({.seed = reading.seed});
    if (!planet || !planet->grid || !planet->materials ||
        planet->grid->totalCellCount != world::planetSurfaceCellCount) {
        return false;
    }

    const auto& grid = *planet->grid;
    const double radiusMeters = grid.planetRadiusMeters;
    constexpr std::size_t selectedCell = 718U;
    const auto& direction = grid.cellDirections[selectedCell];
    reading.launchMode = PlanetLaunchMode::GenerationInspector;
    reading.sessionStage = PlanetSessionStage::GenerationInspector;
    reading.navigationOpen = true;
    const auto probe =
        buildProbedPlanetCell({direction.coordinateX, direction.coordinateY, direction.coordinateZ}, *planet);
    if (!probe || buildProbedPlanetCell({0., 0., 0.}, *planet)) {
        return false;
    }
    reading.probedCell = *probe;
    const auto projection = buildPlanetSessionMap(*planet, 1U, 1U, 1U);
    if (!projection) {
        return false;
    }
    const auto& map = *projection;
    if (map.grid != planet->grid || map.cellArea.values.size() != grid.totalCellCount ||
        reading.probedCell.gridCellIndex != selectedCell ||
        std::abs(map.cellArea.values[selectedCell] - reading.probedCell.gridCellAreaSquareKilometers) > 1.0e-9) {
        return false;
    }

    reading.probedCell.gridCellVolumeCubicMeters = map.cellVolume.values[selectedCell];
    hud.togglePlanetSurfaceInspector();
    hud.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.0,
                                    PlanetSessionStage::GenerationInspector, PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::CellArea, map, selectedCell);
    hud.publishPlanetGridControls(true, grid.panelWidth, grid.totalCellCount, true);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    auto* pause = element("pause-time");
    auto* clock = element("surface-clock");
    const auto pauseOrigin = pause->GetAbsoluteOffset(Rml::BoxArea::Border);
    const auto clockOrigin = clock->GetAbsoluteOffset(Rml::BoxArea::Border);
    if (pauseOrigin.x + pause->GetBox().GetSize(Rml::BoxArea::Border).x > clockOrigin.x &&
        !boxesSeparatedVertically(*pause, *clock)) {
        return false;
    }
    const bool nativeGridVisible =
        element("planet-grid-panel")->IsVisible(true) && element("simulation-input-seed")->GetInnerRML() == "42" &&
        !element("planet-grid-level-standard") && !element("planet-grid-level-high-detail") &&
        element("planet-grid-summary")->GetInnerRML() ==
            std::format("{} cells · 6 × {} × {}", grid.totalCellCount, grid.panelWidth, grid.panelWidth) &&
        element("overlay-cell-area")->IsClassSet("is-active") && element("surface-map-scale")->IsVisible(true) &&
        element("probe-cell-area")->GetInnerRML() == std::format("{:.0f} km²", map.cellArea.values[selectedCell]) &&
        element("probe-cell-volume")->GetInnerRML() ==
            std::format("{:.5g} km³", map.cellVolume.values[selectedCell] * 1.0e-9) &&
        !element("planet-event-panel")->IsVisible(true);
    if (!nativeGridVisible || !boxesSeparatedVertically(*element("next-planet-seed"), *element("surface-map-layers")) ||
        !verifySurfaceHeightInspector(hud, *context, *planet, reading, element, clickElement) ||
        !verifyHydrostaticInspector(hud, *context, *planet, map, selectedCell, element, clickElement) ||
        !verifySupportInspector(hud, *context, *planet, element, clickElement) ||
        !verifyMantleInspector(hud, *context, *planet, element, clickElement) ||
        !verifyReferenceLayers(hud, *context, map, selectedCell, element, clickElement) ||
        !clickElement("previous-planet-seed") || hud.takePlanetSeedStep() != PlanetSeedStep::Previous ||
        !clickElement("next-planet-seed") || hud.takePlanetSeedStep() != PlanetSeedStep::Next) {
        return false;
    }
    if (!clickElement("planet-grid-toggle-mesh")) {
        return false;
    }
    const auto toggle = hud.takePlanetGridControlAction();
    if (!toggle || !toggle->toggleGrid) {
        return false;
    }

    navigation.sessionStage = PlanetSessionStage::GenerationInspector;
    navigation.pickedSurfaceDirection.reset();
    const auto gridPoint = elementCenter(*element("planet-grid-summary")) / pixelDensity;
    SDL_Event gridDown = centerDown;
    gridDown.button.x = gridPoint.x;
    gridDown.button.y = gridPoint.y;
    SDL_Event gridUp = centerUp;
    gridUp.button.x = gridPoint.x;
    gridUp.button.y = gridPoint.y;
    const auto navigate = [&](const SDL_Event& event) {
        static_cast<void>(
            handleSurfaceNavigation(event, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    };
    navigate(gridDown);
    navigate(gridUp);
    const bool gridPanelSwallowedClick = !navigation.pickedSurfaceDirection.has_value();
    navigate(centerDown);
    navigate(centerUp);
    const bool pickedInInspector = navigation.pickedSurfaceDirection.has_value();
    const bool solarDayClicked = clickElement("jump-solar-day");
    const auto solarDay = hud.consumePendingTimeControl();
    const bool inspectorClickJump = clickElement("jump-ten-million-years");
    const auto inspectorTimeControl = hud.consumePendingTimeControl();
    navigate(tabKey);
    const bool tabClearedStalePick = !navigation.opened && !navigation.pickedSurfaceDirection.has_value();

    reading.navigationOpen = false;
    reading.sessionStage = PlanetSessionStage::LivePlay;
    hud.publishPlanetSurfaceOverlay(false, false, false, false, false, false, 0.0, PlanetSessionStage::LivePlay,
                                    PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    return solarDayClicked && solarDay && solarDay->action == orbit::DesktopTimeControl::Action::SolarDay &&
           gridPanelSwallowedClick && pickedInInspector && tabClearedStalePick &&
           !element("planet-generation-banner")->IsVisible(true) && !element("reset-time")->IsVisible(true) &&
           !element("surface-cell-probe")->IsVisible(true) && element("surface-explorer-readings")->IsVisible(true) &&
           !element("jump-hundred-years")->IsVisible(true) && !element("jump-ten-thousand-years")->IsVisible(true) &&
           !element("jump-million-years")->IsVisible(true) &&
           !element("jump-five-hundred-million-years")->IsVisible(true) && !element("jump-one-hour")->IsVisible(true) &&
           element("benchmark-step-count")->GetInnerRML() == "6" && inspectorClickJump && inspectorTimeControl &&
           inspectorTimeControl->action == orbit::DesktopTimeControl::Action::Jump;
}

} // namespace derivean::application::test
