#pragma once

#include "MaterialOverlayChecks.hpp"
#include "input/schema/DesktopViewport.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet/fn/PlanetState.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <RmlUi/Core/Core.h>
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifyInitialMagmaLayers(ui::DiagnosticHud& hud, Rml::Context& context,
                                                   const render::world::PlanetSurfaceMap& map,
                                                   const simulation::magma::MagmaOcean& ocean, std::size_t selectedCell,
                                                   const ElementLookup& element, const ClickElement& clickElement) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace render::world;
    // Zero stays neutral for both uneven extrema and a uniformly neutral layer.
    PlanetSurfaceMapLayer sample;
    sample.values = {-2.0, 0.0, 1.0};
    colorPlanetSurfaceMapLayer(sample, Mode::MagmaBuoyancy);
    const auto neutral = glm::vec4{surfaceMapColor(0.5, Mode::MagmaBuoyancy), 1.0f};
    if (sample.minimum != -2.0 || sample.maximum != 1.0 || sample.colors[1] != neutral ||
        sample.colors[0] != glm::vec4{surfaceMapColor(0.0, Mode::MagmaBuoyancy), 1.0f} ||
        sample.colors[2] != glm::vec4{surfaceMapColor(0.75, Mode::MagmaBuoyancy), 1.0f}) {
        return false;
    }
    // Uniform energy per kilogram on unequal volumes leaves roundoff in column sums.
    for (const auto mode : {Mode::MagmaTemperature, Mode::SpecificEnthalpy, Mode::MagmaBuoyancy}) {
        const double center = mode == Mode::MagmaBuoyancy ? 0. : 3000.;
        const double noise = center == 0. ? 4.e-15 : 2.e-12;
        sample.values = {center - noise, center, center + noise};
        colorPlanetSurfaceMapLayer(sample, mode);
        if (sample.minimum == sample.maximum || sample.colors.front() != sample.colors.back() ||
            sample.colors.front() != glm::vec4{surfaceMapColor(0.5, mode), 1.0f}) {
            return false;
        }
    }
    sample.values = {0.0};
    colorPlanetSurfaceMapLayer(sample, Mode::MagmaBuoyancy);
    if (sample.colors[0] != neutral || selectPlanetSurfaceMapLayer(map, Mode::MagmaBuoyancy) != &map.magmaBuoyancy ||
        map.upperLayerDepthMeters != ocean.upperLayerDepthMeters ||
        selectPlanetSurfaceMapLayer(map, Mode::MagmaTemperature) != &map.magmaTemperature ||
        selectPlanetSurfaceMapLayer(map, Mode::CellVolume) != &map.cellVolume ||
        selectPlanetSurfaceMapLayer(map, Mode::MeltFraction) != &map.meltFraction ||
        ocean.cells.size() != map.grid->totalCellCount || selectedCell >= ocean.cells.size()) {
        return false;
    }
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const auto& cell = ocean.cells[index];
        if (map.magmaTemperature.values[index] != cell.potentialTemperatureKelvin ||
            map.magmaBuoyancy.values[index] != cell.upperLayerBuoyancyMetersPerSecondSquared ||
            map.meltFraction.values[index] != cell.meltFraction || cell.meltFraction < 0 || cell.meltFraction > 1 ||
            map.meltFraction.colors[index] != glm::vec4{surfaceMapColor(cell.meltFraction, Mode::MeltFraction), 1.0f}) {
            return false;
        }
    }
    const auto& temperatures = map.magmaTemperature.values;
    const auto [coldest, hottest] = std::ranges::minmax_element(temperatures);
    const bool uniform = *coldest == *hottest;
    if (map.magmaTemperature.colors[static_cast<std::size_t>(coldest - temperatures.begin())] !=
            glm::vec4{surfaceMapColor(uniform ? 0.5 : 0.0, Mode::MagmaTemperature), 1.0f} ||
        map.magmaTemperature.colors[static_cast<std::size_t>(hottest - temperatures.begin())] !=
            glm::vec4{surfaceMapColor(uniform ? 0.5 : 1.0, Mode::MagmaTemperature), 1.0f}) {
        return false;
    }
    const auto selectLayer = [&](const char* identifier, Mode mode) {
        if (!clickElement(identifier) || hud.consumePendingOrbitalDiagnosticOverlayMode() != mode) {
            return false;
        }
        hud.publishPlanetMap(true, mode, map, selectedCell);
        context.Update();
        return element(identifier)->IsClassSet("is-active") && element("surface-map-scale")->IsVisible(true) &&
               element(identifier)->GetParentNode() == element("surface-map-layers");
    };
    const auto& cell = ocean.cells[selectedCell];
    return selectLayer("overlay-magma-temperature", Mode::MagmaTemperature) &&
           element("surface-map-range")->GetInnerRML().empty() &&
           element("surface-map-scale-title")->GetInnerRML() == "Potential temperature" &&
           element("surface-map-minimum")->GetInnerRML() == std::format("{:.1f} K", *coldest) &&
           element("surface-map-maximum")->GetInnerRML() == std::format("{:.1f} K", *hottest) &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.1f} K", selectedCell, cell.potentialTemperatureKelvin) &&
           selectLayer("overlay-magma-buoyancy", Mode::MagmaBuoyancy) &&
           element("surface-map-scale-title")->GetInnerRML() == "Magma buoyancy · m/s²" &&
           element("surface-map-range")->GetInnerRML() == std::format("Depth {:.0f} m", ocean.upperLayerDepthMeters) &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:+.3g} m/s²", selectedCell, cell.upperLayerBuoyancyMetersPerSecondSquared) &&
           selectLayer("overlay-cell-volume", Mode::CellVolume) && element("volume-depth-controls")->IsVisible(true) &&
           element("surface-map-scale-title")->GetInnerRML() == "Grid cell volume" &&
           element("surface-map-range")->GetInnerRML() == "Depth 0 m" &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.5g} km³", selectedCell, map.cellVolume.values[selectedCell] * 1.0e-9) &&
           clickElement("volume-inner-boundary") &&
           hud.takePlanetGridControlAction().value_or(ui::PlanetGridControlAction{}).depth ==
               ui::PlanetGridControlAction::Depth::InnerBoundary &&
           clickElement("volume-center") &&
           hud.takePlanetGridControlAction().value_or(ui::PlanetGridControlAction{}).depth ==
               ui::PlanetGridControlAction::Depth::Center &&
           selectLayer("overlay-melt-fraction", Mode::MeltFraction) &&
           element("surface-map-range")->GetInnerRML().empty() &&
           element("surface-map-scale-title")->GetInnerRML() == "Melt fraction" &&
           element("surface-map-minimum")->GetInnerRML() == "0%" &&
           element("surface-map-maximum")->GetInnerRML() == "100%" &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.1f}%", selectedCell, 100.0 * cell.meltFraction);
}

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
    auto map = render::world::buildPlanetSurfaceMap(
        planet->grid, 1U, 1U, 1U, planet->incidentSolarIrradianceWattsPerSquareMeter, planet->materials.get());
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
        !verifyInitialMagmaLayers(hud, *context, map, planet->materials->magmaOcean, selectedCell, element,
                                  clickElement) ||
        !clickElement("previous-planet-seed") || hud.takePlanetSeedStep() != PlanetSeedStep::Previous ||
        !clickElement("next-planet-seed") || hud.takePlanetSeedStep() != PlanetSeedStep::Next) {
        return false;
    }
    if (!verifyMaterialOverlay(hud, *context, map, selectedCell, element)) {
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
