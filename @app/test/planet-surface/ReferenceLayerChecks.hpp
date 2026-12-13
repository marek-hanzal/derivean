#pragma once

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <RmlUi/Core/Core.h>
#include <format>

namespace derivean::application::test {

template <typename ElementLookup, typename ClickElement>
[[nodiscard]] inline bool verifyReferenceLayers(ui::DiagnosticHud& hud, Rml::Context& context,
                                                render::world::PlanetSurfaceMap map, std::size_t selectedCell,
                                                const ElementLookup& element, const ClickElement& clickElement) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto selectLayer = [&](const char* identifier, Mode mode) {
        if (!clickElement(identifier) || hud.consumePendingOrbitalDiagnosticOverlayMode() != mode) {
            return false;
        }
        hud.publishPlanetMap(true, mode, map, selectedCell);
        context.Update();
        const bool available = render::world::selectPlanetSurfaceMapLayer(map, mode) != nullptr;
        return element(identifier)->IsClassSet("is-active") &&
               element("surface-map-scale")->IsVisible(true) == available &&
               element("voxel-reading")->IsVisible(true) == (mode == Mode::CellVolume) &&
               element("volume-depth-controls")->IsVisible(true) == (mode == Mode::CellVolume);
    };
    if (!selectLayer("overlay-cell-volume", Mode::CellVolume) ||
        element("surface-map-scale-title")->GetInnerRML() != "Grid cell volume" ||
        element("surface-map-range")->GetInnerRML() != "Depth 0 m" ||
        element("surface-map-here")->GetInnerRML() !=
            std::format("Cell {} · {:.5g} km³", selectedCell, map.cellVolume.values[selectedCell] * 1.0e-9) ||
        !element("voxel-summary")->GetInnerRML().contains("horizontal 0 · depth 0")) {
        return false;
    }

    // A voxel centered on the reference sphere spans two grid cells. A missing profile and an
    // explicitly empty cell must remain distinguishable, even at the same probe and revision.
    auto inventory = world::makeInventory(map.grid, {}, {}, {}).value();
    map.inventory = std::make_shared<const world::MaterialInventory>(inventory);
    hud.publishPlanetMap(true, Mode::CellVolume, map, selectedCell);
    context.Update();
    const auto shares = [&] {
        return element("voxel-parts")->GetInnerRML();
    };
    if (!shares().contains("Material unavailable") || shares().contains("Empty space") ||
        !element("voxel-frames")->GetInnerRML().empty() || !element("voxel-contacts")->GetInnerRML().empty()) {
        return false;
    }
    const auto sample =
        world::sampleVolume(*map.grid, {}, map.grid->cellDirections[selectedCell], map.volumeDepthMeters);
    if (!sample || !world::assignMaterial(inventory, sample->address, {})) {
        return false;
    }
    map.inventory = std::make_shared<const world::MaterialInventory>(std::move(inventory));
    hud.publishPlanetMap(true, Mode::CellVolume, map, selectedCell);
    context.Update();
    if (!shares().contains("Material unavailable") || !shares().contains("Empty space")) {
        return false;
    }
    using Depth = ui::PlanetGridControlAction::Depth;
    const auto selectDepth = [&](const char* identifier, Depth depth) {
        return clickElement(identifier) &&
               hud.takePlanetGridControlAction().value_or(ui::PlanetGridControlAction{}).depth == depth;
    };
    return selectDepth("volume-inner-boundary", Depth::InnerBoundary) && selectDepth("volume-center", Depth::Center) &&
           selectLayer("overlay-solar-energy", Mode::SolarEnergy) &&
           element("solar-energy-unavailable")->IsVisible(true) &&
           element("probe-solar-energy")->GetInnerRML() == "Unavailable" &&
           selectLayer("overlay-solar-irradiance", Mode::SolarIrradiance) &&
           !element("solar-energy-unavailable")->IsVisible(true) &&
           element("surface-map-here")->GetInnerRML() ==
               std::format("Cell {} · {:.2f} W/m²", selectedCell, map.solarIrradiance.values[selectedCell]) &&
           selectLayer("overlay-natural-surface", Mode::NaturalSurface) &&
           !element("solar-energy-unavailable")->IsVisible(true) && selectLayer("overlay-cell-area", Mode::CellArea);
}

} // namespace derivean::application::test
