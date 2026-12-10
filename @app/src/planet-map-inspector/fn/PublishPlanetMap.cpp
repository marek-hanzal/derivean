#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "regional-lid-load-inspector/fn/PublishRegionalLidLoad.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cmath>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                     const render::world::PlanetSurfaceMap& map, std::size_t localRegion,
                                     std::optional<std::size_t> authoritativeCoolingRegion,
                                     bool showSecularThermalLayers) {
    if (document_ == nullptr) {
        return;
    }
    auto* panels = document_->GetElementById("surface-map-panels");
    auto* legend = document_->GetElementById("surface-map-scale");
    if (!panels || !legend) {
        return;
    }
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
    panels->SetProperty("display", navigationOpen ? "block" : "none");
    legend->SetProperty("display", navigationOpen && layer ? "block" : "none");
    const std::size_t lidLoadRegion = authoritativeCoolingRegion.value_or(localRegion);
    const std::optional<render::world::RegionalLidLoad> localLidLoad =
        lidLoadRegion < map.strongestLidLoads.size() ? map.strongestLidLoads[lidLoadRegion] : std::nullopt;
    publishRegionalLidLoad(*document_, navigationOpen && layer != nullptr && mode == LidLoad, lidLoadRegion,
                           localLidLoad);
    if (!navigationOpen) {
        return;
    }
    document_->GetElementById("overlay-natural-surface")->SetClass("is-active", mode == NaturalSurface);
    document_->GetElementById("overlay-thermal-state")->SetClass("is-active", mode == ThermalState);
    document_->GetElementById("overlay-cooling-relief")->SetClass("is-active", mode == CoolingRelief);
    document_->GetElementById("overlay-lid-load")->SetClass("is-active", mode == LidLoad);
    if (auto* geothermalButton = document_->GetElementById("overlay-geothermal-heat-flux")) {
        geothermalButton->SetProperty("display", showSecularThermalLayers ? "block" : "none");
        geothermalButton->SetClass("is-active", mode == GeothermalHeatFlux);
    }
    if (auto* mantleButton = document_->GetElementById("overlay-mantle-potential-temperature")) {
        mantleButton->SetProperty("display", showSecularThermalLayers ? "block" : "none");
        mantleButton->SetClass("is-active", mode == MantlePotentialTemperature);
    }
    if (auto* convectionButton = document_->GetElementById("overlay-mantle-convection")) {
        convectionButton->SetProperty("display", showSecularThermalLayers ? "block" : "none");
        convectionButton->SetClass("is-active", mode == MantleConvection);
    }
    if (auto* platesButton = document_->GetElementById("overlay-tectonic-plates")) {
        platesButton->SetProperty("display", showSecularThermalLayers ? "block" : "none");
        platesButton->SetClass("is-active", mode == TectonicPlates);
    }
    if (auto* stressButton = document_->GetElementById("overlay-lithosphere-stress")) {
        stressButton->SetProperty("display", showSecularThermalLayers ? "block" : "none");
        stressButton->SetClass("is-active", mode == LithosphereStress);
    }
    if (auto* vectorsButton = document_->GetElementById("planet-grid-toggle-vectors")) {
        const bool showPlateVelocity = mode == TectonicPlates && !map.tectonicPlates.values.empty();
        const bool showMantleFlow =
            ((mode == MantleConvection || mode == MantlePotentialTemperature) &&
             !map.mantleHorizontalVelocitiesMetersPerSecond.empty() && !map.mantleConvection.values.empty()) ||
            (mode == LithosphereStress && !map.lithosphereStress.values.empty());
        const char* label = showPlateVelocity ? "Plate velocity [V]"
                            : showMantleFlow  ? "Mantle flow [V]"
                            : (mode == MantlePotentialTemperature && !map.mantlePotentialTemperature.values.empty())
                                ? "Mantle thermal gradient [V]"
                            : (mode == GeothermalHeatFlux && !map.geothermalHeatFlux.values.empty())
                                ? "Heat flux gradient [V]"
                                : "Surface thermal gradient [V]";
        if (vectorsButton->GetInnerRML() != label) {
            vectorsButton->SetInnerRML(label);
        }
    }
    if (!layer) {
        return;
    }
    if (mode == LidLoad) {
        publishRegionalLidLoadLegend(*document_, *layer, localRegion, map.regionalLayersInterpolated);
    } else if (mode == GeothermalHeatFlux) {
        const bool highFluxWatts = std::abs(layer->maximum) >= 1000.0;
        const double displayScale = highFluxWatts ? 1.0e-3 : 1.0;
        const char* valueFormat = highFluxWatts ? "%.1f W/m²" : "%.2f mW/m²";
        const char* rangeFormat = highFluxWatts ? "Δ %.1f W/m²" : "Δ %.2f mW/m²";
        const char* locationFormat = map.secularLayersInterpolated
                                         ? (highFluxWatts ? "Interpolated %.1f W/m²" : "Interpolated %.2f mW/m²")
                                         : (highFluxWatts ? "Here %.1f W/m²" : "Here %.2f mW/m²");
        const double localValue = localRegion < layer->values.size() ? layer->values[localRegion] : 0.0;
        setDocumentElementText(*document_, "surface-map-scale-title", "Geothermal heat flux");
        setDocumentElementNumber(*document_, "surface-map-minimum", valueFormat, layer->minimum * displayScale);
        setDocumentElementNumber(*document_, "surface-map-maximum", valueFormat, layer->maximum * displayScale);
        setDocumentElementNumber(*document_, "surface-map-range", rangeFormat,
                                 (layer->maximum - layer->minimum) * displayScale);
        setDocumentElementNumber(*document_, "surface-map-here", locationFormat, localValue * displayScale);
    } else if (mode == MantlePotentialTemperature) {
        const double localValue = localRegion < layer->values.size() ? layer->values[localRegion] : 0.0;
        const char* locationFormat = map.secularLayersInterpolated ? "Interpolated %.1f K" : "Here %.1f K";
        setDocumentElementText(*document_, "surface-map-scale-title", "Mantle potential temperature");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.1f K", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.1f K", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "Δ %.1f K", layer->maximum - layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-here", locationFormat, localValue);
    } else if (mode == MantleConvection) {
        const double localValue = localRegion < layer->values.size() ? layer->values[localRegion] : 0.0;
        const char* locationFormat = map.secularLayersInterpolated ? "Interpolated %+.2f cm/yr" : "Here %+.2f cm/yr";
        setDocumentElementText(*document_, "surface-map-scale-title", "Mantle upwelling / downwelling");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%+.2f cm/yr", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%+.2f cm/yr", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "±%.2f cm/yr", std::abs(layer->maximum));
        setDocumentElementNumber(*document_, "surface-map-here", locationFormat, localValue);
    } else if (mode == TectonicPlates) {
        const double localSpeed = localRegion < layer->values.size() ? layer->values[localRegion] : 0.0;
        const std::uint32_t localPlateIdentifier =
            localRegion < map.cellPlateIdentifiers.size() ? map.cellPlateIdentifiers[localRegion] : 0U;
        const std::string countText =
            map.activeTectonicPlateCount == 0U
                ? std::string("Magma ocean")
                : (map.activeTectonicPlateCount == 1U ? std::string("Stagnant lid")
                                                      : std::format("{} plates", map.activeTectonicPlateCount));
        const std::string localPlateText =
            localPlateIdentifier == 0U
                ? std::string("Molten · 0.00 cm/yr")
                : (map.activeTectonicPlateCount == 1U
                       ? std::string("Stagnant lid · 0.00 cm/yr")
                       : std::format("Here Plate #{} · {:.2f} cm/yr", localPlateIdentifier, localSpeed));
        setDocumentElementText(*document_, "surface-map-scale-title", "Tectonic plates");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.2f cm/yr", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.2f cm/yr", layer->maximum);
        setDocumentElementText(*document_, "surface-map-range", countText.c_str());
        setDocumentElementText(*document_, "surface-map-here", localPlateText.c_str());
    } else if (mode == LithosphereStress) {
        const double localValue = localRegion < layer->values.size() ? layer->values[localRegion] : 0.0;
        const char* locationFormat = map.secularLayersInterpolated ? "Interpolated %.1f MPa" : "Here %.1f MPa";
        setDocumentElementText(*document_, "surface-map-scale-title", "Lithosphere stress");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.1f MPa", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.1f MPa", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "Δ %.1f MPa", layer->maximum - layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-here", locationFormat, localValue);
    } else {
        const bool elevation = mode == CoolingRelief;
        const bool fineElevation = elevation && std::abs(layer->minimum) < 1.0 && std::abs(layer->maximum) < 1.0;
        const char* valueFormat = elevation ? (fineElevation ? "%.6f m" : "%.2f m") : "%.3f K";
        const char* rangeFormat = elevation ? (fineElevation ? "Span %.6f m" : "Span %.2f m") : "Δ %.3f K";
        const char* locationFormat =
            map.regionalLayersInterpolated
                ? (elevation ? (fineElevation ? "Interpolated %.6f m" : "Interpolated %.2f m") : "Interpolated %.3f K")
                : (elevation ? (fineElevation ? "Here %.6f m" : "Here %.2f m") : "Here %.3f K");
        const double localValue = localRegion < layer->values.size() ? layer->values[localRegion] : 0.0;
        setDocumentElementText(*document_, "surface-map-scale-title",
                               elevation ? "Cooling relief (surface shift)" : "Surface temperature");
        setDocumentElementNumber(*document_, "surface-map-minimum", valueFormat, layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", valueFormat, layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", rangeFormat, layer->maximum - layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-here", locationFormat, localValue);
    }
    auto* ramp = document_->GetElementById("surface-map-ramp");
    const int swatchCount = ramp->GetNumChildren();
    for (int swatchIndex = 0; swatchIndex < swatchCount; ++swatchIndex) {
        const double fraction = layer->maximum > layer->minimum && swatchCount > 1
                                    ? static_cast<double>(swatchIndex) / (swatchCount - 1)
                                    : 0.5;
        const auto color =
            (mode == TectonicPlates ? render::world::tectonicPlateColor(static_cast<std::uint32_t>(swatchIndex + 1))
                                    : (mode == MantleConvection ? render::world::divergingConvectionColor(fraction)
                                                                : render::world::surfaceMapColor(fraction))) *
            255.0f;
        char background[8];
        std::snprintf(background, sizeof(background), "#%02x%02x%02x", static_cast<unsigned>(std::lround(color.r)),
                      static_cast<unsigned>(std::lround(color.g)), static_cast<unsigned>(std::lround(color.b)));
        ramp->GetChild(swatchIndex)->SetProperty("background-color", background);
    }
}

} // namespace derivean::application::ui
