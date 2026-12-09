#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeGranularSurfacePreview() {
    if (granularSurfaceControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    auto controls = std::make_unique<GranularSurfaceControls>(*document_);
    if (!controls->attach()) {
        return false;
    }
    granularSurfaceControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
