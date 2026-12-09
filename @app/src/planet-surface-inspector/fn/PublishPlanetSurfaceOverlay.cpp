#include "ui/service/DiagnosticHud.hpp"

#include <format>
#include <string>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetSurfaceOverlay(bool navigationOpen, bool lookCaptured, bool running, bool computing, bool failed,
    bool livePlay, double fastForwardRemainingSeconds) {
    if (!document_) return;
    if (auto* crosshair = document_->GetElementById("surface-crosshair")) {
        crosshair->SetProperty("display", lookCaptured && !navigationOpen ? "block" : "none");
    }
    for (const char* identifier : {"jump-ten-years", "jump-thousand-years", "jump-hundred-thousand-years", "finish-planet-generation"}) {
        if (auto* button = document_->GetElementById(identifier)) {
            button->SetProperty("display", livePlay ? "none" : "inline-block");
        }
    }
    if (auto* liveJump = document_->GetElementById("jump-one-year")) {
        liveJump->SetProperty("display", livePlay ? "inline-block" : "none");
    }
    if (auto* status = document_->GetElementById("surface-clock-state")) {
        status->SetClass("is-warning", failed || computing);
        const std::string label = failed ? "Step failed" : fastForwardRemainingSeconds > 0.0
            ? std::format("Simulating · {:.2f} h remaining", fastForwardRemainingSeconds / 3600.0)
            : computing ? (livePlay ? "Computing" : "Generating") : running ? "Running" : "Paused";
        if (status->GetInnerRML() != label) status->SetInnerRML(label);
    }
}

} // namespace derivean::application::ui
