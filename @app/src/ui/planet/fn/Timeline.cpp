#include "ui/planet/fn/Inspector.hpp"

#include "planet-run/fn/AgeYears.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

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
        label(document, "age", ageLabel(engine::planetRun::ageYears(time)));
        element(document, "elapsed").SetProperty("width", percentage(time.step, time.stepCount));
    } else {
        label(document, "step", "");
        label(document, "age", "");
        element(document, "elapsed").SetProperty("width", "0%");
    }

    const bool deepAdvanceReady = available && paused && !dayTime && !atDeepEnd;
    for (const char* buttonIdentifier : {"one", "two", "five"}) {
        show(document, buttonIdentifier, !dayTime);
        element(document, buttonIdentifier).SetClass("inactive", !deepAdvanceReady);
    }

    const bool canResume = available && status.phase == Phase::paused && !dayTime &&
                           status.snapshot->sample->time.step < status.targetStep;
    const bool playbackActive = running || canResume || (failed && !dayTime);
    auto& playbackButton = element(document, "playback");
    show(document, "playback", true);
    playbackButton.SetClass("primary", playbackActive);
    playbackButton.SetClass("inactive", !playbackActive);
    const char* playbackText =
        (running || status.phase == Phase::pauseRequested) ? "Pause" : (failed ? "Retry" : "Resume");
    label(document, "playback", playbackText);

    show(document, "enterDayTime", atDeepEnd && paused);
    show(document, "oneSecond", dayTime && paused);
    const bool showTargetControls = interactive && available && !dayTime;
    show(document, "targetControls", showTargetControls);
    show(document, "targetDivider", showTargetControls);
    updateRunToButtonState(document, status);
}

} // namespace derivean::application::ui
