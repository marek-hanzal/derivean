#include "ui/service/DiagnosticHud.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "planet-map-inspector/fn/FormatSolarEnergy.hpp"
#include "planet-map-inspector/fn/PublishMaterialLegend.hpp"
#include "planet-map-inspector/fn/PublishVoxelReading.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

namespace {

using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

std::string formatCellValue(Mode mode, double value) {
    if (!std::isfinite(value)) {
        return "Unavailable";
    }
    switch (mode) {
    case Mode::Density:
        return formatDensity(value);
    case Mode::SpecificInternalEnergy:
        return formatSpecificInternalEnergy(value);
    case Mode::CellVolume:
        return std::format("{:.5g} km³", value * 1.0e-9);
    case Mode::SolarEnergy:
        return formatSolarEnergy(value);
    case Mode::SolarIrradiance:
        return std::format("{:.2f} W/m²", value);
    case Mode::CellArea:
        return std::format("{:.0f} km²", value);
    case Mode::Material:
    case Mode::NaturalSurface:
        return {};
    }
    return {};
}

std::string selectedCellLabel(const render::world::PlanetSurfaceMap& map,
                              const render::world::PlanetSurfaceMapLayer& layer, Mode mode, std::size_t cell) {
    if (cell >= layer.values.size()) {
        return {};
    }
    const double value = layer.values[cell];
    if (mode == Mode::Material || !std::isfinite(value) || (mode == Mode::Density && value == 0.)) {
        const auto reading = render::world::readMapMaterial(map, cell);
        const auto name = materialLabel(reading.state, reading.identity);
        if (reading.state == world::MaterialState::Empty && mode != Mode::Material) {
            return std::format("Cell {} · {} · {}", cell, name, mode == Mode::Density ? "0 kg/m³" : "Undefined");
        }
        return std::format("Cell {} · {}", cell, name);
    }
    return std::format("Cell {} · {}", cell, formatCellValue(mode, value));
}

} // namespace

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                     const render::world::PlanetSurfaceMap& map, std::size_t localCellIndex,
                                     bool hasPlanetEvents) {
    if (!document_) {
        return;
    }
    auto& document = *document_;
    const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
    const auto setElementVisibility = [&](const char* identifier, bool visible) {
        if (auto* element = document.GetElementById(identifier)) {
            element->SetProperty("display", visible ? "block" : "none");
        }
    };
    setElementVisibility("surface-map-panels", navigationOpen);
    setElementVisibility("planet-event-panel", navigationOpen && hasPlanetEvents);
    setElementVisibility("surface-map-scale", navigationOpen && layer);
    const bool showsVoxel = navigationOpen && render::world::usesVolumeDepth(mode) && layer;
    setElementVisibility("volume-read-error", showsVoxel && map.depthReadFailed);
    setElementVisibility("volume-depth-controls", showsVoxel);
    setElementVisibility("voxel-reading", showsVoxel);
    // The document keeps its labels while hidden. A new immutable inventory invalidates
    // them even when the run, depth and probe cell are otherwise indistinguishable.
    try {
        if (showsVoxel &&
            (!map.inventory || displayedInventory_.lock() != map.inventory || displayedVoxelCell_ != localCellIndex ||
             displayedVoxelDepthMeters_ != map.volumeDepthMeters)) {
            if (auto* voxel = document.GetElementById("voxel-reading")) {
                voxel->SetScrollTop(0.f);
            }
            publishVoxelReading(document, map, localCellIndex);
            displayedInventory_ = map.inventory;
            displayedVoxelCell_ = localCellIndex;
            displayedVoxelDepthMeters_ = map.volumeDepthMeters;
        }
    } catch (const world::BlockReadError& failure) {
        displayedInventory_.reset();
        setDocumentElementText(document, "voxel-summary", "Checkpoint read failed");
        setDocumentElementText(document, "voxel-parts", Rml::StringUtilities::EncodeRml(failure.what()).c_str());
        setDocumentElementText(document, "voxel-contacts", "");
        setDocumentElementText(document, "voxel-frames", "");
    }
    setElementVisibility("solar-energy-unavailable", navigationOpen && mode == Mode::SolarEnergy && !layer);
    if (!navigationOpen) {
        return;
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        if (auto* button = document.GetElementById(selector.elementIdentifier)) {
            if (render::world::usesVolumeDepth(selector.overlayMode)) {
                const bool available = render::world::selectPlanetSurfaceMapLayer(map, selector.overlayMode) != nullptr;
                button->SetProperty("display", available ? "block" : "none");
            }
            button->SetClass("is-active", mode == selector.overlayMode);
        }
    }
    if (!layer) {
        return;
    }

    const auto [lowerBound, upperBound] = render::world::surfaceMapScaleBounds(mode, layer->minimum, layer->maximum);
    bool showRamp = true;
    if (mode == Mode::Material || mode == Mode::Density || mode == Mode::SpecificInternalEnergy) {
        showRamp = publishMaterialLegend(document, mode, map);
    } else {
        setElementVisibility("material-legend", false);
    }
    if (showsVoxel) {
        const char* title = mode == Mode::CellVolume               ? "Grid cell volume"
                            : mode == Mode::Density                ? "Density (kg/m³)"
                            : mode == Mode::SpecificInternalEnergy ? "Specific internal energy (J/kg)"
                                                                   : "Material";
        setDocumentElementText(document, "surface-map-scale-title", title);
        const auto depth =
            std::format("{} {} m", map.volumeDepthMeters < 0. ? "Height" : "Depth", std::abs(map.volumeDepthMeters));
        setDocumentElementText(document, "surface-map-range", depth.c_str());
        setDocumentElementText(document, "surface-map-minimum",
                               showRamp ? formatCellValue(mode, lowerBound).c_str() : "");
        setDocumentElementText(document, "surface-map-maximum",
                               showRamp ? formatCellValue(mode, upperBound).c_str() : "");
    } else if (mode == Mode::SolarEnergy) {
        setDocumentElementText(document, "surface-map-scale-title", "Unobstructed solar energy");
        setDocumentElementText(document, "surface-map-range", formatStepDuration(layer->durationSeconds).c_str());
        setDocumentElementText(document, "surface-map-minimum", formatSolarEnergy(lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum", ("Peak " + formatSolarEnergy(upperBound)).c_str());
    } else {
        const bool irradiance = mode == Mode::SolarIrradiance;
        setDocumentElementText(document, "surface-map-scale-title",
                               irradiance ? "Unobstructed solar irradiance" : "Surface cell area");
        setDocumentElementNumber(document, "surface-map-minimum", irradiance ? "%.0f W/m²" : "%.0f km²", lowerBound);
        setDocumentElementNumber(document, "surface-map-maximum", irradiance ? "%.0f W/m²" : "%.0f km²", upperBound);
        setDocumentElementNumber(document, "surface-map-range", irradiance ? "Peak %.2f W/m²" : "Δ %.0f km²",
                                 irradiance ? layer->maximum : layer->maximum - layer->minimum);
    }
    setDocumentElementText(document, "surface-map-here", selectedCellLabel(map, *layer, mode, localCellIndex).c_str());

    if (auto* ramp = document.GetElementById("surface-map-ramp")) {
        ramp->SetProperty("display", showRamp ? "flex" : "none");
        if (!showRamp) {
            return;
        }
        const int swatchCount = ramp->GetNumChildren();
        for (int index = 0; index < swatchCount; ++index) {
            const double fraction = swatchCount > 1 && upperBound > lowerBound
                                        ? static_cast<double>(index) / (swatchCount - 1)
                                        : render::world::constantSurfaceMapFraction(mode);
            const auto color = render::world::surfaceMapColor(fraction, mode);
            ramp->GetChild(index)->SetProperty("background-color", mapColorCode(color));
        }
    }
}

} // namespace derivean::application::ui
