#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

void DiagnosticHud::clearStorageNotice() {
    auto& notice = element(*document_, "storageNotice");
    notice.SetClass("error", false);
    notice.SetClass("pending", false);
    label(*document_, "storageNoticeText", "");
    show(*document_, "storageNotice", false);
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::requestQuit() {
    running_ = false;
}

void DiagnosticHud::updateStorageButtons() {
    // Save/Load controls stay visible in the chrome but permanently disabled during first-class history migration.
    element(*document_, "savePlanet").SetClass("inactive", true);
    element(*document_, "menuSavePlanet").SetClass("inactive", true);
    element(*document_, "loadPlanet").SetClass("inactive", true);
    element(*document_, "menuLoadPlanet").SetClass("inactive", true);
}

} // namespace derivean::application::ui
