#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <string>
#include <string_view>

namespace derivean::application::ui {
namespace {

bool isEmptySpacePickMiss(std::string_view message) noexcept {
    return message.starts_with("No planet surface");
}

} // namespace

void DiagnosticHud::rotate(double horizontalRadians, double verticalRadians) {
    if (!planet_) {
        return;
    }
    if (auto outcome = planet_->rotate(horizontalRadians, verticalRadians); !outcome) {
        setFeedback(outcome.error());
    }
}

void DiagnosticHud::zoom(double factor) {
    if (!planet_) {
        return;
    }
    if (auto outcome = planet_->zoom(factor); !outcome) {
        setFeedback(outcome.error());
    }
}

void DiagnosticHud::selectPlace(float horizontal, float vertical) {
    if (!planet_) {
        return;
    }
    closePointOfInterestPopover();
    closeArchetypePopover();
    closeBolidePopover();
    const double scaledHorizontal = static_cast<double>(horizontal) * static_cast<double>(displayDensityScale_);
    const double scaledVertical = static_cast<double>(vertical) * static_cast<double>(displayDensityScale_);
    auto outcome = planet_->pickPixel(scaledHorizontal, scaledVertical);
    if (outcome) {
        mapOverlay_.suppressInspectionPinAtPlayer = false;
        refreshMapOverlays();
    }
    setFeedback((outcome || isEmptySpacePickMiss(outcome.error())) ? std::string{} : outcome.error());
}

void DiagnosticHud::landOrTeleportAtPlace(float horizontal, float vertical) {
    if (!planet_) {
        return;
    }
    closePointOfInterestPopover();
    closeArchetypePopover();
    closeBolidePopover();
    const double scaledHorizontal = static_cast<double>(horizontal) * static_cast<double>(displayDensityScale_);
    const double scaledVertical = static_cast<double>(vertical) * static_cast<double>(displayDensityScale_);
    auto outcome = planet_->surfaceMapOverlayOpen() ? planet_->teleportSurfacePixel(scaledHorizontal, scaledVertical)
                                                    : planet_->landAtPixel(scaledHorizontal, scaledVertical);
    if (outcome) {
        panelVisibility_.surfaceModeActive = planet_->surfaceActive();
        panelVisibility_.surfaceMapOverlayOpen = planet_->surfaceMapOverlayOpen();
        if (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen) {
            closeAllMapOverlays();
        }
        panelVisibility_.homeMenuVisible = false;
        updateLayout();
    }
    setFeedback((outcome || isEmptySpacePickMiss(outcome.error())) ? std::string{} : outcome.error());
}

} // namespace derivean::application::ui
