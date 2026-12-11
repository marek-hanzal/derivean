#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>

#include <format>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] inline bool isIsostasyDiagnosticOverlayMode(engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    return mode == Elevation || mode == MohoDepth;
}

inline bool publishIsostasyMapLegend(Rml::ElementDocument& document, engine::camera::OrbitalDiagnosticOverlayMode mode,
                                     const render::world::PlanetSurfaceMapLayer& layer, double localValue,
                                     const char* locationPrefix) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    if (mode == Elevation) {
        setDocumentElementText(document, "surface-map-scale-title", "Elevation");
        setDocumentElementNumber(document, "surface-map-minimum", "%+.0f m", layer.minimum);
        setDocumentElementNumber(document, "surface-map-maximum", "%+.0f m", layer.maximum);
        setDocumentElementNumber(document, "surface-map-range", "Δ %.0f m", layer.maximum - layer.minimum);
        setDocumentElementText(document, "surface-map-here",
                               std::format("{} {:+.0f} m", locationPrefix, localValue).c_str());
        return true;
    }
    if (mode == MohoDepth) {
        setDocumentElementText(document, "surface-map-scale-title", "Moho depth");
        setDocumentElementNumber(document, "surface-map-minimum", "%.1f km", layer.minimum);
        setDocumentElementNumber(document, "surface-map-maximum", "%.1f km", layer.maximum);
        setDocumentElementNumber(document, "surface-map-range", "Δ %.1f km", layer.maximum - layer.minimum);
        setDocumentElementText(document, "surface-map-here",
                               std::format("{} {:.1f} km", locationPrefix, localValue).c_str());
        return true;
    }
    return false;
}

} // namespace derivean::application::ui
