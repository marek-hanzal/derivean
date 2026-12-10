#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool DiagnosticHud::initializePlanetEventControls() {
    if (!document_) {
        return false;
    }
    auto controls = std::make_unique<PlanetEventMapControls>();
    if (!controls->initialize(*document_)) {
        return false;
    }
    planetEventControls_ = std::move(controls);
    return true;
}

void DiagnosticHud::publishPlanetEvents(bool opened, const engine::camera::CameraState& camera,
                                        std::span<const engine::planetEvent::PlanetEvent> events,
                                        double frameDeltaSeconds) {
    if (!planetEventControls_) {
        return;
    }
    planetEventControls_->publish(opened, camera, {viewportWidthPixels_, viewportHeightPixels_}, displayDensityScale_,
                                  events, frameDeltaSeconds);
}

std::optional<PlanetEventMapAction> DiagnosticHud::takePlanetEventMapAction() noexcept {
    return planetEventControls_ ? planetEventControls_->takeAction() : std::nullopt;
}

} // namespace derivean::application::ui
