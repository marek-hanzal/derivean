#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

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
    const double scaledX = static_cast<double>(horizontal) * static_cast<double>(displayDensityScale_);
    const double scaledY = static_cast<double>(vertical) * static_cast<double>(displayDensityScale_);
    auto outcome = planet_->pickPixel(scaledX, scaledY);
    setFeedback(outcome ? std::string{} : outcome.error());
}

void DiagnosticHud::landOrTeleportAtPlace(float horizontal, float vertical) {
    if (!planet_) {
        return;
    }
    closePointOfInterestPopover();
    const double scaledX = static_cast<double>(horizontal) * static_cast<double>(displayDensityScale_);
    const double scaledY = static_cast<double>(vertical) * static_cast<double>(displayDensityScale_);
    auto outcome = planet_->surfaceMapOverlayOpen() ? planet_->teleportSurfacePixel(scaledX, scaledY)
                                                    : planet_->landAtPixel(scaledX, scaledY);
    if (outcome) {
        surfaceModeActive_ = planet_->surfaceActive();
        surfaceMapOverlayOpen_ = planet_->surfaceMapOverlayOpen();
        if (surfaceModeActive_ && !surfaceMapOverlayOpen_) {
            closeAllMapOverlays();
        }
        homeMenuVisible_ = false;
        updateLayout();
    }
    setFeedback(outcome ? std::string{} : outcome.error());
}

} // namespace derivean::application::ui
