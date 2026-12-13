#pragma once

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Core.h>
#include <format>

namespace derivean::application::test {

template <typename ElementLookup>
[[nodiscard]] inline bool verifyMaterialOverlay(ui::DiagnosticHud& hud, Rml::Context& context,
                                                render::world::PlanetSurfaceMap& map, std::size_t selectedCell,
                                                const ElementLookup& element) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    hud.publishPlanetMap(true, Mode::CellVolume, map, selectedCell);
    context.Update();
    if (!element("voxel-reading")->IsVisible(true) || !element("voxel-summary")->GetInnerRML().contains("2 cells") ||
        !element("voxel-summary")->GetInnerRML().contains("horizontal 0 · depth 0") ||
        !element("voxel-parts")->GetInnerRML().ends_with("50%") ||
        !element("voxel-parts")->GetInnerRML().contains("Material unavailable") ||
        !element("voxel-contacts")->GetInnerRML().empty()) {
        return false;
    }
    const auto& radii = map.grid->sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, map.grid->planetRadiusMeters);
    if (surface == radii.begin() || surface == radii.end() ||
        !render::world::setVolumeDepth(map, map.grid->planetRadiusMeters - *std::prev(surface))) {
        return false;
    }
    hud.publishPlanetMap(true, Mode::CellVolume, map, selectedCell);
    context.Update();
    const auto owners = element("voxel-parts")->GetInnerRML();
    const auto frames = element("voxel-frames")->GetInnerRML();
    if (!frames.contains("Local 1") || !frames.contains("Local 2") || !frames.contains("50%") ||
        frames.contains("Unresolved") || !owners.contains("1 · silicate") || !owners.contains("2 · silicate") ||
        !element("voxel-contacts")->GetInnerRML().contains("0.015625 m²") || !render::world::setVolumeDepth(map, 0.)) {
        return false;
    }
    hud.publishPlanetMap(true, Mode::SpecificEnthalpy, map, selectedCell);
    context.Update();
    if (element("voxel-reading")->IsVisible(true) || !element("material-unavailable")->IsVisible(true) ||
        !element("material-unavailable-message")->GetInnerRML().starts_with("Gas") ||
        !element("volume-depth-controls")->IsVisible(true) || !render::world::setVolumeDepth(map, 750.) ||
        !render::world::coversPlanetGrid(map.specificEnthalpy, *map.grid)) {
        return false;
    }
    hud.publishPlanetMap(true, Mode::SpecificEnthalpy, map, selectedCell);
    context.Update();
    if (!element("material-reading")->IsVisible(true) || element("material-unavailable")->IsVisible(true) ||
        element("surface-map-minimum")->GetInnerRML() != std::format("{:.0f} J/kg", map.specificEnthalpy.minimum) ||
        element("surface-map-maximum")->GetInnerRML() != std::format("{:.0f} J/kg", map.specificEnthalpy.maximum) ||
        !element("material-phase")->GetInnerRML().contains("GPa") ||
        !element("material-melt")->GetInnerRML().contains("by mass") ||
        !element("material-melt")->GetInnerRML().contains("by volume") ||
        !element("material-viscosity")->GetInnerRML().contains("Pa·s") ||
        !element("material-density")->GetInnerRML().contains("Stored") ||
        !element("material-resolution")->GetInnerRML().starts_with("Mass step · stored 8.88e-16 kg · double ") ||
        element("material-remainders")->GetInnerRML() != "Pending remainders · 0" ||
        element("surface-map-here")->GetInnerRML() !=
            std::format("Cell {} · {:.0f} J/kg", selectedCell, map.specificEnthalpy.values[selectedCell]) ||
        !render::world::setVolumeDepth(map, map.grid->planetRadiusMeters)) {
        return false;
    }
    hud.publishPlanetMap(true, Mode::SpecificEnthalpy, map, selectedCell);
    context.Update();
    return element("material-melt")->GetInnerRML().empty() && element("material-viscosity")->GetInnerRML().empty() &&
           element("material-phase")->GetInnerRML().empty() && element("material-density")->GetInnerRML().empty() &&
           element("material-unavailable")->IsVisible(true) &&
           element("material-unavailable-message")->GetInnerRML().starts_with("Metal") &&
           render::world::setVolumeDepth(map, 0.);
}

} // namespace derivean::application::test
