#include "ui/planet/fn/Inspector.hpp"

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

void displayTimeline(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive) {
    const auto& status = frame.status;
    const bool available = status.snapshot != nullptr;
    const bool running = status.phase == Phase::running || status.phase == Phase::initializing;
    const bool failed = status.phase == Phase::failed;
    const bool paused = status.phase == Phase::paused || failed;
    const bool dayTime = available && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime;
    const bool atDeepEnd =
        available && !dayTime && status.snapshot->sample->time.step == status.configuration.stepCount;

    label(document, "phase", phaseLabel(status));
    auto& phaseDot = element(document, "phaseDot");
    phaseDot.SetClass("running", running);
    phaseDot.SetClass("failed", failed);
    phaseDot.SetClass("dayTime", dayTime);
    show(document, "ageSeparator", available);
    if (available) {
        const auto& time = status.snapshot->sample->time;
        label(document, "step", std::format("Step {} / {}", time.step, time.stepCount));
        label(document, "age", timelineAgeLabel(time));
        element(document, "elapsed").SetProperty("width", percentage(time.step, time.stepCount));
    } else {
        label(document, "step", "");
        label(document, "age", "");
        element(document, "elapsed").SetProperty("width", "0%");
    }

    const bool stepButtonsReady = available && paused && (dayTime || !atDeepEnd);
    constexpr std::array<const char*, 3> stepButtonIdentifiers{"one", "two", "five"};
    constexpr std::array<const char*, 3> deepTimeLabels{"+1", "+2", "+5"};
    constexpr std::array<const char*, 3> dayTimeLabels{"+1m", "+1h", "+1d"};
    for (std::size_t index = 0U; index < stepButtonIdentifiers.size(); ++index) {
        show(document, stepButtonIdentifiers[index], true);
        label(document, stepButtonIdentifiers[index], dayTime ? dayTimeLabels[index] : deepTimeLabels[index]);
        element(document, stepButtonIdentifiers[index]).SetClass("inactive", !stepButtonsReady);
    }

    const bool canResume = available && status.phase == Phase::paused && !dayTime &&
                           status.snapshot->sample->time.step < status.targetStep;
    const bool playbackActive = running || canResume || failed;
    auto& playbackButton = element(document, "playback");
    show(document, "playback", true);
    playbackButton.SetClass("primary", playbackActive);
    playbackButton.SetClass("inactive", !playbackActive);
    const char* playbackText =
        (running || status.phase == Phase::pauseRequested) ? "Pause" : (failed ? "Retry" : "Resume");
    label(document, "playback", playbackText);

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

    const bool showTargetControls = interactive && available;
    show(document, "targetControls", showTargetControls);
    show(document, "targetDivider", showTargetControls);
    auto& destinationInput = element(document, "destination");
    destinationInput.SetClass("inactive", dayTime || !paused);
    if (dayTime) {
        destinationInput.SetAttribute("disabled", "");
    } else {
        destinationInput.RemoveAttribute("disabled");
    }
    updateRunToButtonState(document, status);
}

} // namespace derivean::application::ui
