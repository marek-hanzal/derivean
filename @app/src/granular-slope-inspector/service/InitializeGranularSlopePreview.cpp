#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeGranularSlopePreview() {
    if (granularSlopeControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    auto controls = std::make_unique<GranularSlopeControls>(*document_);
    if (!controls->attach()) {
        return false;
    }
    granularSlopeControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
