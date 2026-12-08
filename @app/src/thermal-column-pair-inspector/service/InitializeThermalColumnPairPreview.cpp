#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeThermalColumnPairPreview() {
    if (thermalColumnPairControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    auto controls = std::make_unique<ThermalColumnPairControls>(*document_);
    if (!controls->attach()) {
        return false;
    }
    thermalColumnPairControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
