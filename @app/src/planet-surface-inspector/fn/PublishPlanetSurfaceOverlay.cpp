#include "ui/service/DiagnosticHud.hpp"

#include <format>
#include <string>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetSurfaceOverlay(bool navigationOpen, bool lookCaptured, bool running, bool computing,
                                                bool failed, bool livePlay, double fastForwardSeconds,
                                                PlanetSessionStage sessionStage, PlanetLaunchMode launchMode,
                                                std::optional<double> pendingStepProgressFraction) {
    if (!document_) {
        return;
    }
    const auto setDisplay = [&](const char* identifier, const char* displayValue) {
        if (auto* element = document_->GetElementById(identifier)) {
            element->SetProperty("display", displayValue);
        }
    };

    const bool playerGenerating = sessionStage == PlanetSessionStage::Generating;
    const bool choosingLanding = sessionStage == PlanetSessionStage::ChooseLanding;
    const bool generationInspectorMode =
        launchMode == PlanetLaunchMode::GenerationInspector || sessionStage == PlanetSessionStage::GenerationInspector;

    setDisplay("surface-crosshair", lookCaptured && !navigationOpen ? "block" : "none");
    setDisplay("surface-time-controls", (playerGenerating || choosingLanding) ? "none" : "flex");
    setDisplay("surface-clock", playerGenerating ? "none" : "flex");

    const bool showMapTimeControls = navigationOpen && !playerGenerating && !choosingLanding;
    setDisplay("surface-time-jumps", showMapTimeControls ? "flex" : "none");
    const bool showSolarDay = showMapTimeControls && generationInspectorMode;
    setDisplay("jump-solar-day", showSolarDay ? "inline-block" : "none");
    if (auto* header = document_->GetElementById("surface-hud")) {
        header->SetClass("has-inspector-jumps", showSolarDay);
        header->SetClass("has-landing-banner", choosingLanding);
    }
    const bool showInspectorGeologicalJumps = generationInspectorMode && !livePlay;
    const bool showDefaultGenerationJumps = !generationInspectorMode && !livePlay;
    for (const char* identifier : {"jump-one-hour", "jump-one-day", "jump-ten-days", "jump-hundred-days"}) {
        setDisplay(identifier, !showInspectorGeologicalJumps ? "inline-block" : "none");
    }
    for (const char* identifier : {"jump-ten-years", "jump-thousand-years", "jump-hundred-thousand-years"}) {
        setDisplay(identifier, showDefaultGenerationJumps ? "inline-block" : "none");
    }
    for (const char* identifier : {
             "jump-hundred-years",
             "jump-ten-thousand-years",
             "jump-million-years",
             "jump-ten-million-years",
             "jump-hundred-million-years",
             "jump-five-hundred-million-years",
         }) {
        setDisplay(identifier, showInspectorGeologicalJumps ? "inline-block" : "none");
    }
    setDisplay("finish-planet-generation", showMapTimeControls && !livePlay ? "inline-block" : "none");
    setDisplay("jump-one-year", livePlay ? "inline-block" : "none");

    if (auto* status = document_->GetElementById("surface-clock-state")) {
        status->SetClass("is-warning", failed || computing);
        std::string label = failed                     ? "Step failed"
                            : fastForwardSeconds > 0.0 ? std::format("Simulating {:.2f} h", fastForwardSeconds / 3600.0)
                            : computing                ? (livePlay ? "Computing" : "Generating")
                            : running                  ? "Running"
                                                       : "Paused";
        if (computing && !failed && pendingStepProgressFraction) {
            label += std::format(" · {:.1f}%", *pendingStepProgressFraction * 100.0);
        }
        if (status->GetInnerRML() != label) {
            status->SetInnerRML(label);
        }
    }
}

} // namespace derivean::application::ui
