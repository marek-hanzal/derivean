#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeGranularPilePreview() {
    if (granularPileControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    auto controls = std::make_unique<GranularPileControls>(*document_);
    if (!controls->attach()) {
        return false;
    }
    granularPileControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
