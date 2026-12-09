#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeFreeSurfaceCrackContactControls() {
    if (!document_) return false;
    auto controls = std::make_unique<FreeSurfaceCrackContactControls>(*document_);
    if (!controls->attach()) return false;
    freeSurfaceCrackContactControls_ = std::move(controls);
    return true;
}

bool DiagnosticHud::handleFreeSurfaceCrackContactKey(SDL_Keycode key) {
    return freeSurfaceCrackContactControls_ && freeSurfaceCrackContactControls_->handleKey(key);
}

} // namespace derivean::application::ui
