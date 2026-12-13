#include "ui/service/DiagnosticHud.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "planet-map-inspector/fn/FormatSolarEnergy.hpp"
#include "planet-map-inspector/fn/PublishVoxelReading.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <cmath>
#include <cstdio>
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
    case Mode::CellVolume:
        return std::format("{:.5g} km³", value * 1.0e-9);
    case Mode::SolarEnergy:
        return formatSolarEnergy(value);
    case Mode::SolarIrradiance:
        return std::format("{:.2f} W/m²", value);
    case Mode::CellArea:
        return std::format("{:.0f} km²", value);
    case Mode::NaturalSurface:
        return {};
    }
    return {};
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
    const bool showsVoxel = navigationOpen && mode == Mode::CellVolume && layer;
    setElementVisibility("volume-depth-controls", showsVoxel);
    setElementVisibility("voxel-reading", showsVoxel);
    // The document keeps its labels while hidden. A new immutable inventory invalidates
    // them even when the run, depth and probe cell are otherwise indistinguishable.
    try {
        if (showsVoxel &&
            (!map.inventory || displayedInventory_.lock() != map.inventory || displayedVoxelCell_ != localCellIndex ||
             displayedVoxelDepthMeters_ != map.volumeDepthMeters)) {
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
            if (selector.overlayMode == Mode::CellVolume) {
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
    if (mode == Mode::CellVolume) {
        setDocumentElementText(document, "surface-map-scale-title", "Grid cell volume");
        const bool fractional = std::round(map.volumeDepthMeters) != map.volumeDepthMeters;
        const auto depthFormat = fractional ? "Depth %.3f m" : "Depth %.0f m";
        const auto heightFormat = fractional ? "Height %.3f m" : "Height %.0f m";
        setDocumentElementNumber(document, "surface-map-range",
                                 map.volumeDepthMeters < 0.0 ? heightFormat : depthFormat,
                                 std::abs(map.volumeDepthMeters));
        setDocumentElementText(document, "surface-map-minimum", formatCellValue(mode, lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum", formatCellValue(mode, upperBound).c_str());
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
    const auto selectedValue =
        localCellIndex < layer->values.size()
            ? std::format("Cell {} · {}", localCellIndex, formatCellValue(mode, layer->values[localCellIndex]))
            : std::string{};
    setDocumentElementText(document, "surface-map-here", selectedValue.c_str());

    if (auto* ramp = document.GetElementById("surface-map-ramp")) {
        const int swatchCount = ramp->GetNumChildren();
        for (int index = 0; index < swatchCount; ++index) {
            const double fraction = swatchCount > 1 && upperBound > lowerBound
                                        ? static_cast<double>(index) / (swatchCount - 1)
                                        : render::world::constantSurfaceMapFraction(mode);
            const auto color = render::world::surfaceMapColor(fraction, mode) * 255.0f;
            char background[8];
            std::snprintf(background, sizeof(background), "#%02x%02x%02x", static_cast<unsigned>(std::lround(color.r)),
                          static_cast<unsigned>(std::lround(color.g)), static_cast<unsigned>(std::lround(color.b)));
            ramp->GetChild(index)->SetProperty("background-color", background);
        }
    }
}

} // namespace derivean::application::ui
