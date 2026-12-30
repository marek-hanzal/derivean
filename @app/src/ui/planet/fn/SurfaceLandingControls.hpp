#pragma once

#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "ui/planet/fn/Elements.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <format>

namespace derivean::application::ui {

inline void displaySurfaceLandingControls(Rml::ElementDocument& document, const PlanetFrame& frame) {
    auto& landButton = element(document, "landSurface");
    const bool returningToActiveSurface = frame.surface.active && frame.surface.mapOverlayOpen;
    if (returningToActiveSurface) {
        label(document, "landSurface", "Return to 3D");
        landButton.SetClass("primary", true);
        landButton.SetClass("inactive", false);
        show(document, "surfaceLandingHint", false);
        return;
    }

    if (frame.surfaceLanding.unlocked) {
        label(document, "landSurface", "Land 3D");
        landButton.SetClass("primary", true);
        landButton.SetClass("inactive", false);
        show(document, "surfaceLandingHint", false);
        return;
    }

    const std::string progressLabel = engine::planetRun::formatSurfaceLandingProgressLabel(frame.surfaceLanding);
    label(document, "landSurface", std::format("3D Locked · {}", progressLabel));
    landButton.SetClass("primary", false);
    landButton.SetClass("inactive", true);
    label(document, "surfaceLandingHint", "Planet forming · unlocks at 4.568 Gyr");
    show(document, "surfaceLandingHint", frame.status.snapshot != nullptr);
}

} // namespace derivean::application::ui
