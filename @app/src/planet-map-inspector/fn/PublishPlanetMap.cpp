#include "ui/service/DiagnosticHud.hpp"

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

void DiagnosticHud::publishPlanetMap(bool navigationOpen, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                     const render::world::PlanetSurfaceMap& map, std::size_t localCellIndex,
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
    if (!navigationOpen) {
        return;
    }
    for (const auto& selector : orbitalOverlaySelectors) {
        if (auto* button = document_->GetElementById(selector.elementIdentifier)) {
            const bool isBaseLayer = selector.overlayMode == NaturalSurface || selector.overlayMode == ThermalState;
            if (!isBaseLayer) {
                button->SetProperty("display", showSecularThermalLayers ? "block" : "none");
            }
            button->SetClass("is-active", mode == selector.overlayMode);
        }
    }
    if (auto* vectorsButton = document_->GetElementById("planet-grid-toggle-vectors")) {
        const bool isCrustOverlay = mode == CrustType || mode == CrustThickness || mode == CrustAge;
        const bool showPlateVelocity =
            (mode == TectonicPlates && !map.tectonicPlates.values.empty()) || (isCrustOverlay && layer != nullptr);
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
    const double localValue = localCellIndex < layer->values.size() ? layer->values[localCellIndex] : 0.0;
    const char* locationPrefix = map.secularLayersInterpolated ? "Interpolated" : "Here";
    if (mode == GeothermalHeatFlux) {
        const bool highFluxWatts = std::abs(layer->maximum) >= 1000.0;
        const double displayScale = highFluxWatts ? 1.0e-3 : 1.0;
        const char* valueFormat = highFluxWatts ? "%.1f W/m²" : "%.2f mW/m²";
        const char* rangeFormat = highFluxWatts ? "Δ %.1f W/m²" : "Δ %.2f mW/m²";
        const std::string localText = highFluxWatts ? std::format("{} {:.1f} W/m²", locationPrefix, localValue * 1.0e-3)
                                                    : std::format("{} {:.2f} mW/m²", locationPrefix, localValue);
        setDocumentElementText(*document_, "surface-map-scale-title", "Geothermal heat flux");
        setDocumentElementNumber(*document_, "surface-map-minimum", valueFormat, layer->minimum * displayScale);
        setDocumentElementNumber(*document_, "surface-map-maximum", valueFormat, layer->maximum * displayScale);
        setDocumentElementNumber(*document_, "surface-map-range", rangeFormat,
                                 (layer->maximum - layer->minimum) * displayScale);
        setDocumentElementText(*document_, "surface-map-here", localText.c_str());
    } else if (mode == MantlePotentialTemperature) {
        setDocumentElementText(*document_, "surface-map-scale-title", "Mantle potential temperature");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.1f K", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.1f K", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "Δ %.1f K", layer->maximum - layer->minimum);
        setDocumentElementText(*document_, "surface-map-here",
                               std::format("{} {:.1f} K", locationPrefix, localValue).c_str());
    } else if (mode == MantleConvection) {
        setDocumentElementText(*document_, "surface-map-scale-title", "Mantle upwelling / downwelling");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%+.2f cm/yr", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%+.2f cm/yr", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "±%.2f cm/yr", std::abs(layer->maximum));
        setDocumentElementText(*document_, "surface-map-here",
                               std::format("{} {:+.2f} cm/yr", locationPrefix, localValue).c_str());
    } else if (mode == TectonicPlates) {
        const std::uint32_t localPlateIdentifier =
            localCellIndex < map.cellPlateIdentifiers.size() ? map.cellPlateIdentifiers[localCellIndex] : 0U;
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
                       : std::format("Here Plate #{} · {:.2f} cm/yr", localPlateIdentifier, localValue));
        setDocumentElementText(*document_, "surface-map-scale-title", "Tectonic plates");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.2f cm/yr", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.2f cm/yr", layer->maximum);
        setDocumentElementText(*document_, "surface-map-range", countText.c_str());
        setDocumentElementText(*document_, "surface-map-here", localPlateText.c_str());
    } else if (mode == LithosphereStress) {
        setDocumentElementText(*document_, "surface-map-scale-title", "Lithosphere stress");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.1f MPa", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.1f MPa", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "Δ %.1f MPa", layer->maximum - layer->minimum);
        setDocumentElementText(*document_, "surface-map-here",
                               std::format("{} {:.1f} MPa", locationPrefix, localValue).c_str());
    } else if (mode == CrustType) {
        const double localThicknessKilometers =
            localCellIndex < map.crustThickness.values.size() ? map.crustThickness.values[localCellIndex] : 0.0;
        const bool hasSolidCrust = map.crustThickness.maximum >= 1.0e-3;
        const std::string rangeText = hasSolidCrust
                                          ? std::format("Continental {:.1f}%", map.continentalAreaFraction * 100.0)
                                          : std::string("No solid crust");
        const bool localIsContinental =
            localCellIndex < map.cellIsContinentalCrust.size() && map.cellIsContinentalCrust[localCellIndex] != 0U;
        const char* kindLabel = localIsContinental ? "Continental" : (localValue >= 20.0 ? "Arc / shelf" : "Oceanic");
        const std::string localText = localThicknessKilometers < 1.0e-3
                                          ? std::string("Molten · 0.0 km")
                                          : std::format("{} {} · {:.0f}%", locationPrefix, kindLabel, localValue);
        setDocumentElementText(*document_, "surface-map-scale-title", "Crust type");
        setDocumentElementText(*document_, "surface-map-minimum", "0% oceanic");
        setDocumentElementText(*document_, "surface-map-maximum", "100% continental");
        setDocumentElementText(*document_, "surface-map-range", rangeText.c_str());
        setDocumentElementText(*document_, "surface-map-here", localText.c_str());
    } else if (mode == CrustThickness) {
        setDocumentElementText(*document_, "surface-map-scale-title", "Crust thickness");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.1f km", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.1f km", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "Δ %.1f km", layer->maximum - layer->minimum);
        setDocumentElementText(*document_, "surface-map-here",
                               std::format("{} {:.1f} km", locationPrefix, localValue).c_str());
    } else if (mode == CrustAge) {
        const double localThicknessKilometers =
            localCellIndex < map.crustThickness.values.size() ? map.crustThickness.values[localCellIndex] : 0.0;
        const bool hasSolidCrust = map.crustThickness.maximum >= 1.0e-3;
        const std::string rangeText = hasSolidCrust
                                          ? std::format("Observed {:.1f}–{:.1f} Myr", layer->minimum, layer->maximum)
                                          : std::string("No solid crust");
        const std::string localText = localThicknessKilometers < 1.0e-3
                                          ? std::string("Molten · 0.0 Myr")
                                          : std::format("{} {:.1f} Myr", locationPrefix, localValue);
        // Map colors anchor 0.0 Myr at swatch 0 (crimson) through layer->maximum at swatch N-1 (violet).
        setDocumentElementText(*document_, "surface-map-scale-title", "Crust age (log)");
        setDocumentElementText(*document_, "surface-map-minimum", "0.0 Myr");
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.1f Myr", layer->maximum);
        setDocumentElementText(*document_, "surface-map-range", rangeText.c_str());
        setDocumentElementText(*document_, "surface-map-here", localText.c_str());
    } else {
        setDocumentElementText(*document_, "surface-map-scale-title", "Surface temperature");
        setDocumentElementNumber(*document_, "surface-map-minimum", "%.3f K", layer->minimum);
        setDocumentElementNumber(*document_, "surface-map-maximum", "%.3f K", layer->maximum);
        setDocumentElementNumber(*document_, "surface-map-range", "Δ %.3f K", layer->maximum - layer->minimum);
        setDocumentElementText(*document_, "surface-map-here",
                               std::format("{} {:.3f} K", locationPrefix, localValue).c_str());
    }
    auto* ramp = document_->GetElementById("surface-map-ramp");
    const int swatchCount = ramp->GetNumChildren();
    const bool hasSolidCrust = map.crustThickness.maximum >= 1.0e-3;
    constexpr glm::vec3 moltenPlaceholderColor{0.18f, 0.16f, 0.20f};
    for (int swatchIndex = 0; swatchIndex < swatchCount; ++swatchIndex) {
        const double uniformFraction = swatchCount > 1 ? static_cast<double>(swatchIndex) / (swatchCount - 1) : 0.5;
        const double fraction = layer->maximum > layer->minimum ? uniformFraction : 0.5;
        const auto color =
            (mode == TectonicPlates
                 ? render::world::tectonicPlateColor(static_cast<std::uint32_t>(swatchIndex + 1))
                 : (mode == MantleConvection
                        ? render::world::divergingConvectionColor(fraction)
                        : (mode == CrustType
                               ? (hasSolidCrust ? render::world::crustCompositionColor(uniformFraction)
                                                : moltenPlaceholderColor)
                               : (mode == CrustAge
                                      ? (hasSolidCrust ? render::world::crustAgeRampColor(
                                                             layer->maximum > 1.0e-9 ? uniformFraction : 0.0)
                                                       : moltenPlaceholderColor)
                                      : render::world::surfaceMapColor(fraction))))) *
            255.0f;
        char background[8];
        std::snprintf(background, sizeof(background), "#%02x%02x%02x", static_cast<unsigned>(std::lround(color.r)),
                      static_cast<unsigned>(std::lround(color.g)), static_cast<unsigned>(std::lround(color.b)));
        ramp->GetChild(swatchIndex)->SetProperty("background-color", background);
    }
}

} // namespace derivean::application::ui
