#include "ui/planet/fn/Inspector.hpp"

#include "ui/planet/fn/DeepTimeProgressEstimator.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

#include <array>
#include <format>

namespace derivean::application::ui {

using engine::planetRun::Phase;

const char* phaseLabel(const engine::planetRun::Status& status) noexcept {
    switch (status.phase) {
    case Phase::empty:
        return "No planet";
    case Phase::initializing:
        return "Starting…";
    case Phase::running:
        return "Running";
    case Phase::pauseRequested:
        return "Pausing…";
    case Phase::paused:
        return status.snapshot && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime ? "Day Time"
                                                                                                            : "Paused";
    case Phase::failed:
        return "Failed";
    }
    return "Paused";
}

void displayTimeline(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive,
                     DeepTimeProgressEstimateState& progressEstimateState, double monotonicNowSeconds) {
    const auto& status = frame.status;
    const bool available = status.snapshot != nullptr;
    const bool failed = status.phase == Phase::failed;
    const bool paused = status.phase == Phase::paused || failed;
    const bool dayTime = available && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime;
    const bool isSandboxShowcase =
        status.configuration.initializationMode == engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    const bool atDeepEnd =
        available && !dayTime && status.snapshot->sample->time.step == status.configuration.stepCount;

    show(document, "ageSeparator", available);
    std::uint64_t currentStep = 0U;
    std::uint64_t stepCount = status.configuration.stepCount;
    if (available) {
        const auto& time = status.snapshot->sample->time;
        currentStep = time.step;
        stepCount = time.stepCount > 0U ? time.stepCount : status.configuration.stepCount;
        label(document, "step", std::format("{} / {}", time.step, time.stepCount));
        label(document, "age", timelineAgeLabel(time));
        element(document, "elapsed").SetProperty("width", percentage(time.step, time.stepCount));
    } else {
        label(document, "step", "");
        label(document, "age", "");
        element(document, "elapsed").SetProperty("width", "0%");
    }

    const DeepTimeProgressEstimateDisplay progressEstimate =
        updateDeepTimeProgressEstimate(progressEstimateState,
                                       DeepTimeProgressEstimateInput{
                                           .runIdentity = status.runIdentity,
                                           .seed = status.configuration.seed,
                                           .stepCount = stepCount,
                                           .currentStep = currentStep,
                                           .targetStep = status.targetStep,
                                           .running = status.phase == Phase::running,
                                           .fastGenerationMode = frame.fastGenerationMode,
                                           .visible = available && !dayTime && !isSandboxShowcase,
                                       },
                                       monotonicNowSeconds);
    auto& generationProgressElement = element(document, "generationProgress");
    show(document, "generationProgress", progressEstimate.visible);
    generationProgressElement.SetClass("completed", progressEstimate.visible && progressEstimate.completed);
    label(document, "generationProgress", progressEstimate.visible ? progressEstimate.labelText : std::string{});

    const bool stepButtonsReady = available && paused && (dayTime || !atDeepEnd);
    constexpr std::array<const char*, 3> stepButtonIdentifiers{"one", "two", "five"};
    constexpr std::array<const char*, 3> deepTimeLabels{"+1", "+2", "+5"};
    constexpr std::array<const char*, 3> dayTimeLabels{"+1m", "+1h", "+1d"};
    for (std::size_t index = 0U; index < stepButtonIdentifiers.size(); ++index) {
        show(document, stepButtonIdentifiers[index], true);
        label(document, stepButtonIdentifiers[index], dayTime ? dayTimeLabels[index] : deepTimeLabels[index]);
        element(document, stepButtonIdentifiers[index]).SetClass("inactive", !stepButtonsReady);
    }

    const bool modeToggleReady = available && paused;
    auto& modeButton = element(document, "timeMode");
    show(document, "timeMode", true);
    label(document, "timeMode", dayTime ? "Deep Time" : "Day Time");
    modeButton.SetClass("primary", atDeepEnd && paused);
    modeButton.SetClass("chosen", dayTime && paused);
    modeButton.SetClass("inactive", !modeToggleReady);

    auto& fastButton = element(document, "fastGeneration");
    show(document, "fastGeneration", true);
    fastButton.SetClass("chosen", available && frame.fastGenerationMode);
    fastButton.SetClass("inactive", !available);

    show(document, "targetControls", interactive);
    show(document, "targetDivider", interactive);
    auto& destinationInput = element(document, "destination");
    const bool destinationEditable = available && paused && !dayTime;
    destinationInput.SetClass("inactive", !destinationEditable);
    if (!destinationEditable) {
        destinationInput.SetAttribute("disabled", "");
    } else {
        destinationInput.RemoveAttribute("disabled");
    }
    updatePlaybackButtonState(document, status);
}

} // namespace derivean::application::ui
