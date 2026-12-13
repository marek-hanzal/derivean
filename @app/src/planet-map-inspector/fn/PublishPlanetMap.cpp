#include "ui/service/DiagnosticHud.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "planet-map-inspector/fn/FormatHydrostaticReading.hpp"
#include "planet-map-inspector/fn/FormatSolarEnergy.hpp"
#include "planet-map-inspector/fn/PublishHydrostaticProfile.hpp"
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
    case Mode::Gravity:
        return formatGravity(value);
    case Mode::Pressure:
        return formatPressure(value);
    case Mode::Density:
        return formatDensity(value);
    case Mode::SpecificInternalEnergy:
        return formatSpecificInternalEnergy(value);
    case Mode::EnergyDeviation:
        return formatEnergyDeviation(value);
    case Mode::Temperature:
        return formatTemperature(value);
    case Mode::MeltFraction:
        return formatMeltFraction(value);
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
    if (render::world::isHydrostaticLayer(mode)) {
        return "All cells · " + formatCellValue(mode, layer.values.front());
    }
    if (cell >= layer.values.size()) {
        return {};
    }
    const double value = layer.values[cell];
    if (render::world::isSilicateLayer(mode)) {
        const auto reading = render::world::readMapMaterial(map, cell);
        if (!reading.silicate) {
            return std::format("Cell {} · {} · {}", cell, materialLabel(reading.state, reading.identity),
                               formatPressure(map.hydrostatics->selected.pressurePascals));
        }
        return std::format("Cell {} · {} · {} melt", cell, formatTemperature(reading.silicate->temperatureKelvin),
                           formatMeltFraction(reading.silicate->meltMassFraction));
    }
    if (mode == Mode::Material || mode == Mode::EnergyDeviation || !std::isfinite(value) ||
        (mode == Mode::Density && value == 0.)) {
        const auto reading = render::world::readMapMaterial(map, cell);
        const auto name = materialLabel(reading.state, reading.identity);
        if (reading.state == world::MaterialState::Empty && mode != Mode::Material) {
            return std::format("Cell {} · {} · {}", cell, name, mode == Mode::Density ? "0 kg/m³" : "Undefined");
        }
        if (mode == Mode::EnergyDeviation && reading.specificInternalEnergyJoulesPerKilogram) {
            return std::format("Cell {} · {} · {}", cell, name,
                               std::isfinite(value) ? formatEnergyDeviation(value) : "No reference");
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
    const bool hasProfile = render::world::hasHydrostaticLayers(map);
    setElementVisibility("surface-hydrostatic-profile", hasProfile);
    if (hasProfile &&
        (displayedProfile_.lock() != map.hydrostaticProfile || displayedProfileDepthMeters_ != map.volumeDepthMeters)) {
        publishHydrostaticProfile(document, map);
        displayedProfile_ = map.hydrostaticProfile;
        displayedProfileDepthMeters_ = map.volumeDepthMeters;
    }
    setElementVisibility("surface-map-panels", navigationOpen);
    setElementVisibility("planet-event-panel", navigationOpen && hasPlanetEvents);
    setElementVisibility("surface-map-scale", navigationOpen && layer);
    const bool showsDepth = navigationOpen && render::world::usesVolumeDepth(mode) && layer;
    const bool showsProfile = showsDepth && render::world::isHydrostaticLayer(mode);
    const bool showsDeviation = showsDepth && mode == Mode::EnergyDeviation;
    const bool showsSilicate = showsDepth && render::world::isSilicateLayer(mode);
    const bool shortLegend = showsProfile || showsDeviation || showsSilicate;
    const bool showsVoxel = showsDepth && !shortLegend;
    if (auto* header = document.GetElementById("surface-hud")) {
        header->SetClass("has-short-legend", shortLegend);
    }
    setElementVisibility("hydrostatic-reading", showsProfile);
    const auto& interval = map.meltingInterval;
    const bool showsInterval = showsSilicate && interval && localCellIndex < map.temperature.values.size() &&
                               std::isfinite(map.temperature.values[localCellIndex]);
    setElementVisibility("silicate-reading", showsInterval);
    if (showsInterval) {
        const auto summary = std::format(
            "Pressure {} · Melting starts {} · Ends {}", formatPressure(map.hydrostatics->selected.pressurePascals),
            formatTemperature(interval->solidusKelvin), formatTemperature(interval->liquidusKelvin));
        setDocumentElementText(document, "silicate-reading", summary.c_str());
    }
    setElementVisibility("volume-read-error", showsDepth && map.depthReadFailed);
    setElementVisibility("volume-depth-controls", showsDepth);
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
        if (selector.overlayMode == mode) {
            setDocumentElementText(document, "surface-map-scale-title", selector.legendTitle);
        }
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
    if (render::world::isMaterialLayer(mode)) {
        showRamp = publishMaterialLegend(document, mode, map);
    } else {
        setElementVisibility("material-legend", false);
    }
    if (showsProfile) {
        const auto& sample = map.hydrostatics->selected;
        const auto other = mode == Mode::Gravity ? "Pressure " + formatPressure(sample.pressurePascals)
                                                 : "Gravity " + formatGravity(sample.gravityMetersPerSecondSquared);
        const auto summary =
            other + " · Reference density " + formatDensity(sample.referenceDensityKilogramsPerCubicMeter);
        setDocumentElementText(document, "hydrostatic-reading", summary.c_str());
    }
    if (showsDepth) {
        const auto depth =
            std::format("{} {} m", map.volumeDepthMeters < 0. ? "Height" : "Depth", std::abs(map.volumeDepthMeters));
        setDocumentElementText(document, "surface-map-range", depth.c_str());
        setDocumentElementText(document, "surface-map-minimum",
                               showRamp ? formatCellValue(mode, lowerBound).c_str() : "");
        setDocumentElementText(document, "surface-map-maximum",
                               showRamp ? formatCellValue(mode, upperBound).c_str() : "");
    } else if (mode == Mode::SolarEnergy) {
        setDocumentElementText(document, "surface-map-range", formatStepDuration(layer->durationSeconds).c_str());
        setDocumentElementText(document, "surface-map-minimum", formatSolarEnergy(lowerBound).c_str());
        setDocumentElementText(document, "surface-map-maximum", ("Peak " + formatSolarEnergy(upperBound)).c_str());
    } else {
        const bool irradiance = mode == Mode::SolarIrradiance;
        setDocumentElementNumber(document, "surface-map-minimum", irradiance ? "%.0f W/m²" : "%.0f km²", lowerBound);
        setDocumentElementNumber(document, "surface-map-maximum", irradiance ? "%.0f W/m²" : "%.0f km²", upperBound);
        setDocumentElementNumber(document, "surface-map-range", irradiance ? "Peak %.2f W/m²" : "Δ %.0f km²",
                                 irradiance ? layer->maximum : layer->maximum - layer->minimum);
    }
    setDocumentElementText(document, "surface-map-here", selectedCellLabel(map, *layer, mode, localCellIndex).c_str());

    if (auto* ramp = document.GetElementById("surface-map-ramp")) {
        ramp->SetClass("is-diverging", showsDeviation);
        setDocumentElementText(document, "surface-map-zero", showsDeviation && showRamp ? "0 J/kg" : "");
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
