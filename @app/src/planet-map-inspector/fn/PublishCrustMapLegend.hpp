#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/fn/ColorCrustSurfaceMapLayers.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>

#include <cstddef>
#include <format>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] inline bool isCrustDiagnosticOverlayMode(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == CrustType || mode == CrustThickness || mode == CrustAge || mode == CrustTemperature ||
           mode == CrustRadiogenicHeat;
}

inline bool publishCrustMapLegend(Rml::ElementDocument& document, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                  const render::world::PlanetSurfaceMap& map,
                                  const render::world::PlanetSurfaceMapLayer& layer, std::size_t localCellIndex,
                                  double localValue, const char* locationPrefix) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    const double localThicknessKilometers =
        localCellIndex < map.crustThickness.values.size() ? map.crustThickness.values[localCellIndex] : 0.0;
    const bool hasSolidCrust = map.crustThickness.maximum >= render::world::minimumVisibleCrustThicknessKilometers;
    const bool localMolten = localThicknessKilometers < render::world::minimumVisibleCrustThicknessKilometers;

    if (mode == CrustType) {
        const std::string rangeText = hasSolidCrust
                                          ? std::format("Continental {:.1f}%", map.continentalAreaFraction * 100.0)
                                          : std::string("No solid crust");
        const bool localIsContinental =
            localCellIndex < map.cellIsContinentalCrust.size() && map.cellIsContinentalCrust[localCellIndex] != 0U;
        const char* kindLabel = localIsContinental ? "Continental" : (localValue >= 20.0 ? "Arc / shelf" : "Oceanic");
        const std::string localText = localMolten
                                          ? std::string("Molten · 0.0 km")
                                          : std::format("{} {} · {:.0f}%", locationPrefix, kindLabel, localValue);
        setDocumentElementText(document, "surface-map-scale-title", "Crust type");
        setDocumentElementText(document, "surface-map-minimum", "0% oceanic");
        setDocumentElementText(document, "surface-map-maximum", "100% continental");
        setDocumentElementText(document, "surface-map-range", rangeText.c_str());
        setDocumentElementText(document, "surface-map-here", localText.c_str());
        return true;
    }
    if (mode == CrustThickness) {
        setDocumentElementText(document, "surface-map-scale-title", "Crust thickness");
        setDocumentElementNumber(document, "surface-map-minimum", "%.1f km", layer.minimum);
        setDocumentElementNumber(document, "surface-map-maximum", "%.1f km", layer.maximum);
        setDocumentElementNumber(document, "surface-map-range", "Δ %.1f km", layer.maximum - layer.minimum);
        setDocumentElementText(document, "surface-map-here",
                               std::format("{} {:.1f} km", locationPrefix, localValue).c_str());
        return true;
    }
    if (mode == CrustAge) {
        const std::string rangeText = hasSolidCrust
                                          ? std::format("Observed {:.1f}–{:.1f} Myr", layer.minimum, layer.maximum)
                                          : std::string("No solid crust");
        const std::string localText =
            localMolten ? std::string("Molten · 0.0 Myr") : std::format("{} {:.1f} Myr", locationPrefix, localValue);
        // Map colors anchor 0.0 Myr at swatch 0 (crimson) through layer.maximum at swatch N-1 (violet).
        setDocumentElementText(document, "surface-map-scale-title", "Crust age (log)");
        setDocumentElementText(document, "surface-map-minimum", "0.0 Myr");
        setDocumentElementNumber(document, "surface-map-maximum", "%.1f Myr", layer.maximum);
        setDocumentElementText(document, "surface-map-range", rangeText.c_str());
        setDocumentElementText(document, "surface-map-here", localText.c_str());
        return true;
    }
    if (mode == CrustTemperature) {
        const bool hasValidTemperature = hasSolidCrust && layer.maximum > 0.0;
        const bool localMissingTemperature = localMolten || localValue <= 0.0;
        const std::string rangeText = hasValidTemperature ? std::format("Δ {:.1f} K", layer.maximum - layer.minimum)
                                                          : std::string("No solid crust");
        const std::string localText = localMissingTemperature ? std::string("Molten · 0 K")
                                                              : std::format("{} {:.1f} K", locationPrefix, localValue);
        setDocumentElementText(document, "surface-map-scale-title", "Crust mean temperature");
        setDocumentElementNumber(document, "surface-map-minimum", "%.1f K", layer.minimum);
        setDocumentElementNumber(document, "surface-map-maximum", "%.1f K", layer.maximum);
        setDocumentElementText(document, "surface-map-range", rangeText.c_str());
        setDocumentElementText(document, "surface-map-here", localText.c_str());
        return true;
    }
    if (mode == CrustRadiogenicHeat) {
        const std::string rangeText = hasSolidCrust
                                          ? std::format("Observed {:.1f}–{:.1f} mW/m²", layer.minimum, layer.maximum)
                                          : std::string("No solid crust");
        const std::string localText = localMolten ? std::string("Molten · 0.0 mW/m²")
                                                  : std::format("{} {:.1f} mW/m²", locationPrefix, localValue);
        // Map colors anchor 0.0 mW/m^2 at swatch 0 through layer.maximum at swatch N-1.
        setDocumentElementText(document, "surface-map-scale-title", "Crust radiogenic heat");
        setDocumentElementText(document, "surface-map-minimum", "0.0 mW/m²");
        setDocumentElementNumber(document, "surface-map-maximum", "%.1f mW/m²", layer.maximum);
        setDocumentElementText(document, "surface-map-range", rangeText.c_str());
        setDocumentElementText(document, "surface-map-here", localText.c_str());
        return true;
    }
    return false;
}

} // namespace derivean::application::ui
