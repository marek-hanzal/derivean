#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

void DiagnosticHud::rotate(double horizontalRadians, double verticalRadians) {
    if (!planet_) {
        return;
    }
    if (auto outcome = planet_->rotate(horizontalRadians, verticalRadians); !outcome) {
        feedback_ = outcome.error();
        updateFeedback();
    }
}

void DiagnosticHud::zoom(double factor) {
    if (!planet_) {
        return;
    }
    if (auto outcome = planet_->zoom(factor); !outcome) {
        feedback_ = outcome.error();
        updateFeedback();
    }
}

void DiagnosticHud::selectPlace(float horizontal, float vertical) {
    if (!planet_) {
        return;
    }
    const double scaledX = static_cast<double>(horizontal) * static_cast<double>(displayDensityScale_);
    const double scaledY = static_cast<double>(vertical) * static_cast<double>(displayDensityScale_);
    auto outcome = planet_->surfaceFlatMap() ? planet_->teleportSurfacePixel(scaledX, scaledY)
                                             : planet_->pickPixel(scaledX, scaledY);
    if (!outcome) {
        feedback_ = outcome.error();
    } else {
        feedback_.clear();
    }
    updateFeedback();
}

} // namespace derivean::application::ui
