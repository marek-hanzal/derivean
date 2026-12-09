#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetSurfaceOverlay(bool navigationOpen, bool lookCaptured, bool running, bool computing, bool failed) {
    if (!document_) return;
    if (auto* crosshair = document_->GetElementById("surface-crosshair")) {
        crosshair->SetProperty("display", lookCaptured && !navigationOpen ? "block" : "none");
    }
    if (auto* status = document_->GetElementById("surface-clock-state")) {
        status->SetClass("is-warning", failed || computing);
        const char* label = failed ? "Step failed" : (computing ? "Computing" : (running ? "Running" : "Paused"));
        if (status->GetInnerRML() != label) status->SetInnerRML(label);
    }
}

} // namespace derivean::application::ui
