#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeViscousMomentumPreview() {
    if (viscousMomentumControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    auto controls = std::make_unique<ViscousMomentumControls>(*document_);
    if (!controls->attach()) {
        return false;
    }
    viscousMomentumControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
