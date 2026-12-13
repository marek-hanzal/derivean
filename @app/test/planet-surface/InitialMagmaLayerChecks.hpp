#pragma once

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Core.h>

#include <algorithm>
#include <format>
#include <numeric>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifyInitialMagmaLayers(ui::DiagnosticHud& hud, Rml::Context& context,
                                                   const render::world::PlanetSurfaceMap& map,
                                                   const simulation::planet::PlanetMaterials& materials,
                                                   std::size_t selectedCell, const ElementLookup& element,
                                                   const ClickElement& clickElement) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace render::world;
    const auto& ocean = materials.magmaOcean;
    const auto& columns = materials.atmosphere.columns;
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
    for (const auto mode : {Mode::SurfaceContactTemperature, Mode::SilicateVapor, Mode::MagmaTemperature,
                            Mode::SpecificInternalEnergy, Mode::MagmaBuoyancy}) {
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
        selectPlanetSurfaceMapLayer(map, Mode::FreeSurface) != &map.freeSurface || map.freeSurface.minimum != 0. ||
        map.freeSurface.maximum != 0. || map.freeSurface.partialCoverage ||
        map.upperLayerDepthMeters != ocean.upperLayerDepthMeters ||
        selectPlanetSurfaceMapLayer(map, Mode::MagmaTemperature) != &map.magmaTemperature ||
        selectPlanetSurfaceMapLayer(map, Mode::SurfaceContactTemperature) != &map.surfaceContactTemperature ||
        selectPlanetSurfaceMapLayer(map, Mode::SilicateVapor) != &map.silicateVapor ||
        columns.size() != map.grid->totalCellCount ||
        selectPlanetSurfaceMapLayer(map, Mode::CellVolume) != &map.cellVolume ||
        selectPlanetSurfaceMapLayer(map, Mode::MeltFraction) != &map.meltFraction ||
        ocean.cells.size() != map.grid->totalCellCount || selectedCell >= ocean.cells.size()) {
        return false;
    }
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const auto& cell = ocean.cells[index];
        const auto& gas = columns[index];
        const double vaporMass = std::accumulate(gas.vaporElements.begin(), gas.vaporElements.end(), 0.);
        if (map.surfaceContactTemperature.values[index] != gas.contactTemperatureKelvin ||
            map.silicateVapor.values[index] != vaporMass / map.grid->cellAreasSquareMeters[index] ||
            map.magmaTemperature.values[index] != cell.potentialTemperatureKelvin ||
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
               element(identifier)->GetParentNode() ==
                   element(mode == Mode::CellVolume ? "volume-layer-options" : "surface-map-layers");
    };
    const auto& cell = ocean.cells[selectedCell];
    return selectLayer("overlay-free-surface", Mode::FreeSurface) &&
           element("surface-map-scale-title")->GetInnerRML() == "Free surface height" &&
           element("surface-map-here")->GetInnerRML() == std::format("Cell {} · +0 m", selectedCell) &&
           element("probe-surface-height")->GetInnerRML() == "+0 m" &&
           selectLayer("overlay-magma-temperature", Mode::MagmaTemperature) &&
           element("surface-map-range")->GetInnerRML().empty() &&
           element("surface-map-scale-title")->GetInnerRML() == "Potential temperature" &&
           element("surface-map-minimum")->GetInnerRML() == std::format("{:.1f} K", *coldest) &&
           element("surface-map-maximum")->GetInnerRML() == std::format("{:.1f} K", *hottest) &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.1f} K", selectedCell, cell.potentialTemperatureKelvin) &&
           selectLayer("overlay-magma-buoyancy", Mode::MagmaBuoyancy) &&
           element("surface-map-scale-title")->GetInnerRML() == "Magma buoyancy · m/s²" &&
           element("surface-map-range")->GetInnerRML() ==
               std::format("Reference depth {:.0f} m", ocean.upperLayerDepthMeters) &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:+.3g} m/s²", selectedCell, cell.upperLayerBuoyancyMetersPerSecondSquared) &&
           selectLayer("overlay-surface-contact-temperature", Mode::SurfaceContactTemperature) &&
           element("surface-map-scale-title")->GetInnerRML() == "Surface contact temperature" &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.1f} K", selectedCell, columns[selectedCell].contactTemperatureKelvin) &&
           element("probe-contact-temperature")->GetInnerRML() ==
               std::format("{:.1f} K", columns[selectedCell].contactTemperatureKelvin) &&
           selectLayer("overlay-silicate-vapor", Mode::SilicateVapor) &&
           element("surface-map-scale-title")->GetInnerRML() == "Silicate vapor" &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.4g} kg/m²", selectedCell, map.silicateVapor.values[selectedCell]) &&
           element("probe-silicate-vapor")->GetInnerRML() ==
               std::format("{:.4g} kg/m²", map.silicateVapor.values[selectedCell]) &&
           clickElement("overlay-advected-mass") &&
           hud.consumePendingOrbitalDiagnosticOverlayMode() == Mode::AdvectedMass &&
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

} // namespace derivean::application::test
