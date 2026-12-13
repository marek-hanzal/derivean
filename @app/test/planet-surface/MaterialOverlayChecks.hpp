#pragma once

#include "planet-map-inspector/fn/PublishAdvectedMass.hpp"
#include "planet-probe/fn/PointMotion.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <RmlUi/Core/Core.h>
#include <format>
#include <limits>

namespace derivean::application::test {

template <typename ElementLookup>
[[nodiscard]] inline bool verifyMaterialOverlay(ui::DiagnosticHud& hud, Rml::Context& context,
                                                render::world::PlanetSurfaceMap& map, std::size_t selectedCell,
                                                const ElementLookup& element) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    render::world::PlanetSurfaceMapLayer partial;
    const auto unavailable = std::numeric_limits<double>::quiet_NaN();
    partial.values = {unavailable, 4., -3., unavailable};
    render::world::colorPlanetSurfaceMapLayer(partial, Mode::PressureAnomaly);
    if (!partial.partialCoverage || partial.minimum != -3. || partial.maximum != 4. || partial.colors.size() != 4 ||
        partial.colors.front() != partial.colors.back() || partial.colors.front() == partial.colors[1] ||
        partial.colors.front() == partial.colors[2]) {
        return false;
    }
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
    hud.publishPlanetMap(true, Mode::SpecificInternalEnergy, map, selectedCell);
    context.Update();
    if (element("voxel-reading")->IsVisible(true) || !element("material-unavailable")->IsVisible(true) ||
        !element("material-unavailable-message")->GetInnerRML().starts_with("Gas") ||
        !element("volume-depth-controls")->IsVisible(true) || !render::world::setVolumeDepth(map, 750.) ||
        !render::world::coversPlanetGrid(map.materialSlice.specificInternalEnergy, *map.grid)) {
        return false;
    }
    hud.publishPlanetMap(true, Mode::AdvectedMass, map, selectedCell);
    context.Update();
    const auto* transport = render::world::selectPlanetSurfaceMapLayer(map, Mode::AdvectedMass);
    if (!transport || transport->minimum != 0. || transport->maximum != 0. || transport->partialCoverage ||
        !element("advected-reading")->IsVisible(true) || element("material-reading")->IsVisible(true) ||
        element("surface-map-scale-title")->GetInnerRML() != "Advected mass fraction" ||
        element("surface-map-here")->GetInnerRML() != std::format("Cell {} · 0%", selectedCell) ||
        !element("advected-summary")->GetInnerRML().ends_with("0 origins") ||
        !element("advected-first-origin")->GetInnerRML().empty() ||
        !element("advected-second-origin")->GetInnerRML().empty()) {
        return false;
    }
    // A foreign insert contributes only to total mass. Two entries through
    // different faces came from the same origin and outrank the larger single arrival.
    const auto portion = [](double kilograms, unsigned column, std::uint8_t side) {
        return world::MaterialPortion{
            .balance = world::makeBalance(kilograms, 1.).value(), .origin = {0, {column, 0, 1}}, .entrySide = side};
    };
    const std::array portions{portion(60., 0, 6), portion(15., 3, 6), portion(6., 1, 0), portion(11., 2, 1),
                              portion(8., 1, 2)};
    const world::MaterialView view{.owner = portions.front().origin,
                                   .state = world::MaterialState::Separate,
                                   .portions = portions,
                                   .inventory = map.inventory.get()};
    ui::publishAdvectedMass(*element("advected-summary")->GetOwnerDocument(), view);
    context.Update();
    if (world::advectedMassFraction(view) != .25 ||
        element("advected-summary")->GetInnerRML() != "Advected 25 of 100 kg · 2 origins" ||
        !element("advected-first-origin")->GetInnerRML().starts_with("From cell 1 · shell 1 · 14 kg") ||
        !element("advected-second-origin")->GetInnerRML().starts_with("From cell 2 · shell 1 · 11 kg")) {
        return false;
    }
    const auto position =
        world::probeCube(*map.grid, map.grid->cellDirections[selectedCell], map.volumeDepthMeters).centerMeters;
    const auto motion = simulation::planet::pointMotion(*map.materials, position);
    const auto verifyLayer = [&](Mode mode, const char* title, double expected, const char* unit) {
        const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
        hud.publishPlanetMap(true, mode, map, selectedCell);
        context.Update();
        return layer && layer->values[selectedCell] == expected && !element("advected-reading")->IsVisible(true) &&
               element("surface-map-scale-title")->GetInnerRML() == title &&
               element("surface-map-here")->GetInnerRML().ends_with(unit) &&
               element("material-reading")->IsVisible(true) && element("volume-depth-controls")->IsVisible(true);
    };
    const auto& anomaly = map.materialSlice.pressureAnomaly;
    if (anomaly.colors.empty() || !std::ranges::all_of(anomaly.colors, [&](const auto& color) {
            return color == anomaly.colors.front();
        })) {
        return false;
    }
    if (!motion || !verifyLayer(Mode::Pressure, "Local pressure", motion->pressurePascals, "Pa") ||
        !verifyLayer(Mode::PressureAnomaly, "Pressure anomaly · below resolution", motion->pressureAnomalyPascals,
                     "Pa") ||
        !verifyLayer(Mode::FlowSpeed, "Flow speed", motion->speedMetersPerSecond, "m/s") ||
        !verifyLayer(Mode::Density, "Bulk density", motion->densityKilogramsPerCubicMeter, "kg/m³")) {
        return false;
    }
    auto& pressure = map.materialSlice.pressure;
    pressure.values[selectedCell] = unavailable;
    render::world::colorPlanetSurfaceMapLayer(pressure, Mode::Pressure);
    hud.publishPlanetMap(true, Mode::Pressure, map, selectedCell);
    context.Update();
    if (!element("missing-material-key")->IsVisible(true) || !element("surface-map-scale")->IsVisible(true) ||
        element("material-unavailable")->IsVisible(true) || element("material-reading")->IsVisible(true) ||
        !element("surface-map-here")->GetInnerRML().ends_with("Unavailable")) {
        return false;
    }
    pressure.values[selectedCell] = motion->pressurePascals;
    render::world::colorPlanetSurfaceMapLayer(pressure, Mode::Pressure);
    hud.publishPlanetMap(true, Mode::SpecificInternalEnergy, map, selectedCell);
    context.Update();
    if (element("missing-material-key")->IsVisible(true) ||
        !element("material-energy-reference")->GetInnerRML().contains("solidus at 0 Pa") ||
        !element("material-reading")->IsVisible(true) || element("material-unavailable")->IsVisible(true) ||
        element("surface-map-minimum")->GetInnerRML() !=
            std::format("{:.0f} J/kg", map.materialSlice.specificInternalEnergy.minimum) ||
        element("surface-map-maximum")->GetInnerRML() !=
            std::format("{:.0f} J/kg", map.materialSlice.specificInternalEnergy.maximum) ||
        !element("material-phase")->GetInnerRML().contains("GPa") ||
        !element("material-melt")->GetInnerRML().contains("by mass") ||
        !element("material-melt")->GetInnerRML().contains("by volume") ||
        !element("material-viscosity")->GetInnerRML().contains("Pa·s") ||
        !element("material-density")->GetInnerRML().contains("Stored") ||
        !element("material-resolution")->GetInnerRML().starts_with("Mass step · stored 8.88e-16 kg · double ") ||
        element("material-remainders")->GetInnerRML() != "Pending remainders · 0" ||
        element("surface-map-here")->GetInnerRML() !=
            std::format("Cell {} · {:.0f} J/kg", selectedCell,
                        map.materialSlice.specificInternalEnergy.values[selectedCell]) ||
        !render::world::setVolumeDepth(map, map.grid->planetRadiusMeters)) {
        return false;
    }
    hud.publishPlanetMap(true, Mode::SpecificInternalEnergy, map, selectedCell);
    context.Update();
    return element("material-melt")->GetInnerRML().empty() && element("material-viscosity")->GetInnerRML().empty() &&
           element("material-phase")->GetInnerRML().empty() && element("material-density")->GetInnerRML().empty() &&
           element("material-unavailable")->IsVisible(true) &&
           element("material-unavailable-message")->GetInnerRML().starts_with("Metal") &&
           render::world::setVolumeDepth(map, 0.);
}

} // namespace derivean::application::test
