#include "ui/service/DiagnosticHud.hpp"

#include <memory>
#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializePlanetLandingControls() {
    if (!document_) return false;
    auto controls = std::make_unique<PlanetLandingControls>();
    if (!controls->attach(*document_)) return false;
    planetLandingControls_ = std::move(controls);
    return true;
}

bool DiagnosticHud::takeLandingConfirmationRequested() noexcept {
    return planetLandingControls_ && planetLandingControls_->takeLandingConfirmationRequested();
}

bool DiagnosticHud::takeRetryGenerationRequested() noexcept {
    return planetLandingControls_ && planetLandingControls_->takeRetryGenerationRequested();
}

} // namespace derivean::application::ui
