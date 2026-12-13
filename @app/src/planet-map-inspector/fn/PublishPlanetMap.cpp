#include "ui/service/DiagnosticHud.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "camera/fn/IsMaterialLayer.hpp"
#include "planet-map-inspector/fn/FormatSolarEnergy.hpp"
#include "planet-map-inspector/fn/PublishMaterialReading.hpp"
#include "planet-map-inspector/fn/PublishTransferReading.hpp"
#include "planet-map-inspector/fn/PublishVoxelReading.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/overlay/constant/OrbitalOverlaySelectors.hpp"

#include <cmath>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::application::ui {

namespace {

using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

const char* depthLayerTitle(Mode mode) {
    switch (mode) {
    case Mode::Pressure:
        return "Local pressure";
    case Mode::PressureAnomaly:
        return "Pressure minus shell reference";
    case Mode::FlowSpeed:
        return "Flow speed";
    case Mode::Density:
        return "Bulk density";
    case Mode::AdvectedMass:
        return "Advected mass fraction";
    case Mode::SpecificInternalEnergy:
        return "Specific internal energy";
    default:
        return "Grid cell volume";
    }
}

std::string formatCellValue(Mode mode, double value) {
    if (!std::isfinite(value)) {
        return "Unavailable";
    }
    switch (mode) {
    case Mode::FreeSurface:
        return std::format("{:+.5g} m", value);
    case Mode::SilicateVapor:
        return std::format("{:.4g} kg/m²", value);
    case Mode::SurfaceContactTemperature:
    case Mode::MagmaTemperature:
        return std::format("{:.1f} K", value);
    case Mode::MagmaBuoyancy:
        return std::format("{:+.3g} m/s²", value);
    case Mode::SpecificInternalEnergy:
        return std::format("{:.0f} J/kg", value);
    case Mode::Pressure:
        return std::format("{:.5g} Pa", value);
    case Mode::PressureAnomaly:
        return std::format("{:+.4g} Pa", value);
    case Mode::FlowSpeed:
        return std::format("{:.4g} m/s", value);
    case Mode::Density:
        return std::format("{:.1f} kg/m³", value);
    case Mode::CellVolume:
        return std::format("{:.5g} km³", value * 1.0e-9);
    case Mode::AdvectedMass:
        return std::format("{:.4g}%", value * 100.);
    case Mode::MeltFraction:
        return std::format("{:.1f}%", value * 100.0);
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
    const bool showsMaterial = navigationOpen && isMaterialLayer(mode);
    const bool measured =
        layer && localCellIndex < layer->values.size() && std::isfinite(layer->values[localCellIndex]);
    setElementVisibility("missing-material-key", showsMaterial && layer && layer->partialCoverage);
    setElementVisibility("volume-depth-controls",
                         showsMaterial || (navigationOpen && mode == Mode::CellVolume && layer));
    const bool showsVoxel = navigationOpen && mode == Mode::CellVolume && layer;
    setElementVisibility("voxel-reading", showsVoxel);
    const bool showsTransfers = showsVoxel && map.inventory && !map.inventory->history.empty();
    setElementVisibility("voxel-transfers", showsTransfers);
    // The document keeps its labels while hidden. A new immutable inventory invalidates
    // them even when the run, depth and probe cell are otherwise indistinguishable.
    try {
        if (showsVoxel &&
            (!map.inventory || displayedInventory_.lock() != map.inventory || displayedVoxelCell_ != localCellIndex ||
             displayedVoxelDepthMeters_ != map.volumeDepthMeters)) {
            publishVoxelReading(document, map, localCellIndex);
            if (showsTransfers) {
                publishTransferReading(document, map, localCellIndex);
            }
            displayedInventory_ = map.inventory;
            displayedVoxelCell_ = localCellIndex;
            displayedVoxelDepthMeters_ = map.volumeDepthMeters;
        }
        const bool showAdvectedMass = mode == Mode::AdvectedMass;
        setElementVisibility("advected-reading", showsMaterial && measured && showAdvectedMass);
        setElementVisibility("material-reading", showsMaterial && measured && !showAdvectedMass);
        setElementVisibility("material-unavailable", showsMaterial && !layer);
        if (showsMaterial) {
            setDocumentElementText(document, "material-unavailable-title", depthLayerTitle(mode));
            publishMaterialReading(document, map, localCellIndex, measured, showAdvectedMass);
        }
    } catch (const world::BlockReadError& failure) {
        displayedInventory_.reset();
        setElementVisibility("voxel-reading", false);
        setElementVisibility("voxel-transfers", false);
        setElementVisibility("material-reading", false);
        setElementVisibility("advected-reading", false);
        setElementVisibility("material-unavailable", true);
        setElementVisibility("surface-map-scale", false);
        setDocumentElementText(document, "material-unavailable-depth", "Checkpoint read failed");
        setDocumentElementText(document, "material-unavailable-message", failure.what());
    }
    setElementVisibility("solar-energy-unavailable", navigationOpen && mode == Mode::SolarEnergy && !layer);
    if (!navigationOpen) {
        return;
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        if (auto* button = document.GetElementById(selector.elementIdentifier)) {
            if (selector.overlayMode == Mode::SurfaceContactTemperature ||
                selector.overlayMode == Mode::SilicateVapor || selector.overlayMode == Mode::MagmaTemperature ||
                selector.overlayMode == Mode::MeltFraction || selector.overlayMode == Mode::MagmaBuoyancy ||
                selector.overlayMode == Mode::FreeSurface || selector.overlayMode == Mode::CellVolume) {
                const bool available = render::world::selectPlanetSurfaceMapLayer(map, selector.overlayMode) != nullptr;
                button->SetProperty("display", available ? "block" : "none");
            }
            button->SetClass("is-active", mode == selector.overlayMode);
        }
    }
    if (!layer) {
        return;
    }

    const auto [lowerBound, upperBound] =
        render::world::surfaceMapScaleBounds(mode, layer->minimum, layer->maximum, layer->displayResolution);
    if (mode == Mode::FreeSurface) {
        setDocumentElementText(document, "surface-map-scale-title", "Free surface height");
        setDocumentElementText(document, "surface-map-range", "Relative to reference sphere");
        setDocumentElementText(document, "surface-map-minimum", formatCellValue(mode, lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum", formatCellValue(mode, upperBound).c_str());
    } else if (mode == Mode::MagmaBuoyancy) {
        setDocumentElementText(document, "surface-map-scale-title", "Magma buoyancy · m/s²");
        setDocumentElementNumber(document, "surface-map-range", "Reference depth %.0f m", map.upperLayerDepthMeters);
        setDocumentElementNumber(document, "surface-map-minimum", "Inward %+.3g", lowerBound);
        setDocumentElementNumber(document, "surface-map-maximum", "Outward %+.3g", upperBound);
    } else if (mode == Mode::SurfaceContactTemperature || mode == Mode::SilicateVapor) {
        setDocumentElementText(document, "surface-map-scale-title",
                               mode == Mode::SilicateVapor ? "Silicate vapor" : "Surface contact temperature");
        setDocumentElementText(document, "surface-map-range", "Year 0");
        setDocumentElementText(document, "surface-map-minimum", formatCellValue(mode, lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum", formatCellValue(mode, upperBound).c_str());
    } else if (mode == Mode::MagmaTemperature || mode == Mode::MeltFraction) {
        const bool temperature = mode == Mode::MagmaTemperature;
        setDocumentElementText(document, "surface-map-scale-title",
                               temperature ? "Potential temperature" : "Melt fraction");
        setDocumentElementText(document, "surface-map-range", "");
        setDocumentElementNumber(document, "surface-map-minimum", temperature ? "%.1f K" : "%.0f%%",
                                 temperature ? lowerBound : lowerBound * 100.0);
        setDocumentElementNumber(document, "surface-map-maximum", temperature ? "%.1f K" : "%.0f%%",
                                 temperature ? upperBound : upperBound * 100.0);
    } else if (mode == Mode::CellVolume || showsMaterial) {
        const bool belowResolution = mode == Mode::PressureAnomaly && lowerBound == upperBound;
        setDocumentElementText(document, "surface-map-scale-title",
                               belowResolution ? "Pressure anomaly · below resolution" : depthLayerTitle(mode));
        const bool fractional = std::round(map.volumeDepthMeters) != map.volumeDepthMeters;
        const auto depthFormat = fractional ? "Depth %.3f m" : "Depth %.0f m";
        const auto heightFormat = fractional ? "Height %.3f m" : "Height %.0f m";
        setDocumentElementNumber(document, "surface-map-range",
                                 map.volumeDepthMeters < 0.0 ? heightFormat : depthFormat,
                                 std::abs(map.volumeDepthMeters));
        setDocumentElementText(document, "surface-map-minimum",
                               formatCellValue(mode, belowResolution ? -layer->displayResolution : lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum",
                               formatCellValue(mode, belowResolution ? layer->displayResolution : upperBound).c_str());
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
