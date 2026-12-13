#pragma once

#include "MaterialMapFixture.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <RmlUi/Core/Box.h>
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
        const bool voxelVisible = render::world::usesVolumeDepth(mode) && mode != Mode::EnergyDeviation;
        return element(identifier)->IsClassSet("is-active") &&
               element("surface-map-scale")->IsVisible(true) == available &&
               element("voxel-reading")->IsVisible(true) == voxelVisible &&
               element("volume-depth-controls")->IsVisible(true) == render::world::usesVolumeDepth(mode);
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
    const auto replace = [&](std::shared_ptr<const world::MaterialInventory> stock) {
        map = render::world::buildPlanetSurfaceMap(map.grid, map.visualRevision, map.worldRunIdentifier,
                                                   map.snapshotRevision, map.solarIrradiance.values, std::move(stock));
    };
    auto inventory = world::makeInventory(map.grid, {}, {}, {}).value();
    replace(std::make_shared<const world::MaterialInventory>(inventory));
    hud.publishPlanetMap(true, Mode::CellVolume, map, selectedCell);
    context.Update();
    const auto shares = [&] {
        return element("voxel-parts")->GetInnerRML();
    };
    if (element("overlay-gravity")->IsVisible(true) || element("overlay-pressure")->IsVisible(true) ||
        element("overlay-temperature")->IsVisible(true) || element("overlay-melt-fraction")->IsVisible(true) ||
        element("overlay-shear-strength")->IsVisible(true) || element("overlay-shell-thickness")->IsVisible(true) ||
        !shares().contains("Material unavailable") || shares().contains("Empty space") ||
        !element("voxel-frames")->GetInnerRML().empty() || !element("voxel-contacts")->GetInnerRML().empty()) {
        return false;
    }
    const auto sample =
        world::sampleVolume(*map.grid, {}, map.grid->cellDirections[selectedCell], map.volumeDepthMeters);
    if (!sample || !world::assignMaterial(inventory, sample->address, {})) {
        return false;
    }
    replace(std::make_shared<const world::MaterialInventory>(std::move(inventory)));
    hud.publishPlanetMap(true, Mode::CellVolume, map, selectedCell);
    context.Update();
    if (!shares().contains("Material unavailable") || !shares().contains("Empty space")) {
        return false;
    }
    const auto textContains = [&](const char* name, const char* text) {
        return element(name)->GetInnerRML().contains(text);
    };
    if (!selectLayer("overlay-material", Mode::Material) || !textContains("surface-map-here", "Empty") ||
        !textContains("material-legend", "Empty") || !textContains("material-legend", "Unavailable") ||
        element("surface-map-ramp")->IsVisible(true) || !selectLayer("overlay-density", Mode::Density) ||
        !textContains("surface-map-here", "Empty · 0 kg/m³") ||
        !selectLayer("overlay-specific-internal-energy", Mode::SpecificInternalEnergy) ||
        !textContains("surface-map-here", "Empty · Undefined") ||
        !selectLayer("overlay-energy-deviation", Mode::EnergyDeviation) ||
        element("surface-map-ramp")->IsVisible(true) || !textContains("material-legend", "Unavailable") ||
        !textContains("surface-map-here", "Empty · Undefined")) {
        return false;
    }
    replace(materialMapFixture(map.grid));
    const auto checkProbe = [&](const char* name, const char* density, const char* energy, const char* deviation) {
        PlanetGenerationDiagnosticsReading reading{};
        reading.launchMode = PlanetLaunchMode::GenerationInspector;
        reading.navigationOpen = true;
        reading.sessionStage = PlanetSessionStage::GenerationInspector;
        reading.probedCell.material = render::world::readMapMaterial(map, selectedCell);
        hud.publishPlanetGenerationDiagnostics(reading);
        context.Update();
        return element("probe-gravity")->GetInnerRML() == "Unavailable" &&
               element("probe-reference-density")->GetInnerRML() == "Unavailable" &&
               element("probe-pressure")->GetInnerRML() == "Unavailable" &&
               element("probe-material")->GetInnerRML() == name && element("probe-density")->GetInnerRML() == density &&
               element("probe-specific-internal-energy")->GetInnerRML() == energy &&
               element("probe-energy-deviation")->GetInnerRML() == deviation;
    };
    const auto checkDeviation = [&](const char* signedValue) {
        return selectLayer("overlay-energy-deviation", Mode::EnergyDeviation) &&
               textContains("surface-map-here", signedValue) && textContains("surface-map-minimum", "-131072 J/kg") &&
               textContains("surface-map-maximum", "+131072 J/kg") && textContains("surface-map-zero", "0 J/kg") &&
               element("surface-map-ramp")->IsVisible(true);
    };
    if (!checkProbe("Empty", "0 kg/m³", "Undefined", "Undefined") || !render::world::setVolumeDepth(map, .001) ||
        !selectLayer("overlay-density", Mode::Density) || !textContains("surface-map-here", "3210 kg/m³") ||
        !textContains("surface-map-maximum", "kg/m³") || !element("surface-map-ramp")->IsVisible(true) ||
        !checkProbe("silicate v1", "3210 kg/m³", "3980000 J/kg", "-20000 J/kg") || !checkDeviation("-20000 J/kg") ||
        !render::world::setVolumeDepth(map, map.grid->planetRadiusMeters) ||
        !selectLayer("overlay-specific-internal-energy", Mode::SpecificInternalEnergy) ||
        !textContains("surface-map-here", "4520000 J/kg") || !textContains("surface-map-maximum", "J/kg") ||
        !element("surface-map-zero")->GetInnerRML().empty() ||
        !checkProbe("metal v1", "9520 kg/m³", "4520000 J/kg", "+20000 J/kg") || !checkDeviation("+20000 J/kg")) {
        return false;
    }
    hud.resizeViewport(1600, 1200, 2.f);
    context.Update();
    const auto bottom = [&](const char* identifier) {
        auto* panel = element(identifier);
        return panel->GetAbsoluteOffset(Rml::BoxArea::Border).y + panel->GetBox().GetSize(Rml::BoxArea::Border).y;
    };
    const auto legendTop = element("surface-map-scale")->GetAbsoluteOffset(Rml::BoxArea::Border).y;
    auto* zero = element("surface-map-zero");
    const bool readable =
        bottom("surface-inspector") <= legendTop && bottom("surface-map-panels") <= legendTop &&
        bottom("probe-energy-deviation") <= bottom("surface-inspector-scroll") &&
        zero->GetScrollWidth() <= zero->GetClientWidth() + 1.f &&
        zero->GetScrollHeight() <= zero->GetClientHeight() + 1.f &&
        element("surface-map-scale")->GetScrollWidth() <= element("surface-map-scale")->GetClientWidth() + 1.f;
    std::printf("[energy-deviation] 800x600, probe %.0f, panels %.0f, legend %.0f, zero %.0f x %.0f, %s\n",
                bottom("probe-energy-deviation"), bottom("surface-map-panels"), legendTop, zero->GetClientWidth(),
                zero->GetClientHeight(), readable ? "PASS" : "FAIL");
    hud.resizeViewport(2880, 1800, 2.f);
    context.Update();
    if (!readable || !selectLayer("overlay-material", Mode::Material) || !textContains("material-legend", "metal v1") ||
        !textContains("voxel-parts", "metal")) {
        return false;
    }
    // With an even panel width the origin touches eight cells. Their shares and contacts need a scrollbar.
    if (!selectLayer("overlay-density", Mode::Density)) {
        return false;
    }
    auto* summary = element("voxel-summary");
    auto* voxel = element("voxel-reading");
    auto* scale = element("surface-map-scale");
    std::printf(
        "[material-legend] center summary %.0f × %.0f px, viewport %.0f × %.0f px, scale %.0f, scroll height %.0f\n",
        summary->GetClientWidth(), summary->GetClientHeight(), voxel->GetClientWidth(), voxel->GetClientHeight(),
        scale->GetClientWidth(), voxel->GetScrollHeight());
    if (summary->GetClientWidth() < .8f * scale->GetClientWidth() ||
        summary->GetClientHeight() > 0.4f * voxel->GetClientHeight() ||
        voxel->GetScrollWidth() > voxel->GetClientWidth() + 1.f) {
        return false;
    }
    if (map.grid->panelWidth % 2 == 0) {
        voxel->SetScrollTop(voxel->GetScrollHeight());
        context.Update();
        if (voxel->GetScrollTop() <= 0.f ||
            voxel->GetScrollTop() + voxel->GetClientHeight() < voxel->GetScrollHeight() - 1.f) {
            return false;
        }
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
