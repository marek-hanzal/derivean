#pragma once

#include "planet-map-inspector/fn/FormatMapCell.hpp"
#include "planet-map-inspector/fn/PublishMaterialLegend.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

namespace derivean::application::ui {

inline void publishMapRamp(Rml::ElementDocument& document, engine::camera::OrbitalDiagnosticOverlayMode mode,
                           double lowerBound, double upperBound, bool showRamp, bool diverging) {
    const bool varying = upperBound > lowerBound;
    if (auto* ramp = document.GetElementById("surface-map-ramp")) {
        ramp->SetClass("is-diverging", diverging);
        const auto zero = diverging && showRamp ? formatCellValue(mode, 0.) : std::string{};
        setDocumentElementText(document, "surface-map-zero", zero.c_str());
        ramp->SetProperty("display", showRamp ? "flex" : "none");
        if (!showRamp) {
            return;
        }
        const int swatchCount = ramp->GetNumChildren();
        for (int index = 0; index < swatchCount; ++index) {
            const double fraction = swatchCount > 1 && varying
                                        ? static_cast<double>(index) / (swatchCount - 1)
                                        : render::world::constantSurfaceMapFraction(mode, lowerBound);
            // Equal color steps on a cube-root mass scale, including the zero swatch.
            const double massFraction =
                mode == engine::camera::OrbitalDiagnosticOverlayMode::Lava ? fraction * fraction * fraction : fraction;
            const auto color = render::world::surfaceMapColor(massFraction, mode);
            ramp->GetChild(index)->SetProperty("background-color", mapColorCode(color));
        }
    }
}

} // namespace derivean::application::ui
