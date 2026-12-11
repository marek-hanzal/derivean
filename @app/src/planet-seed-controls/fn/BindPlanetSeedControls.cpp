#include "ui/service/DiagnosticHud.hpp"

#include <memory>
#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializePlanetSeedControls() {
    if (!document_) {
        return false;
    }
    auto controls = std::make_unique<PlanetSeedControls>();
    if (!controls->attach(*document_)) {
        return false;
    }
    planetSeedControls_ = std::move(controls);
    return true;
}

std::optional<PlanetSeedStep> DiagnosticHud::takePlanetSeedStep() noexcept {
    return planetSeedControls_ ? planetSeedControls_->takeStep() : std::nullopt;
}

} // namespace derivean::application::ui
