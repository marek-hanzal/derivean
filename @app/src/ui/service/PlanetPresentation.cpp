#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <format>

namespace derivean::application::ui {
namespace {
using engine::planetRun::Phase;

std::string phaseLabel(const engine::planetRun::Status& status) {
    switch (status.phase) {
    case Phase::empty:
        return "No planet available";
    case Phase::initializing:
        return "Building planet";
    case Phase::running:
        return "Calculating";
    case Phase::pauseRequested:
        return "Pausing…";
    case Phase::failed:
        return "Calculation failed";
    case Phase::paused:
        if (status.snapshot) {
            const auto& time = status.snapshot->sample->time;
            if (time.mode == simulation::time::TimeMode::DayTime) {
                return "Day Time · Paused";
            }
            if (time.step == time.stepCount) {
                return "Deep Time complete";
            }
        }
        return "Paused";
    }
    return {};
}

void displayTimeline(Rml::ElementDocument& document, const PlanetFrame& frame) {
    const auto& status = frame.status;
    const auto* time = status.snapshot ? &status.snapshot->sample->time : nullptr;
    const auto count = status.configuration.stepCount;
    label(document, "phase", phaseLabel(status));
    label(document, "step", std::format("Step {} / {}", time ? std::to_string(time->step) : "—", count));
    label(document, "age", time ? ageLabel(engine::planetRun::ageYears(*time)) : "Age pending");
    label(document, "goal", std::format("Target {}", status.targetStep));
    element(document, "elapsed").SetProperty("width", time ? percentage(time->step, count) : "0%");
    element(document, "timeline").SetClass("long", count > 99999999);
    const bool waiting = status.phase == Phase::pauseRequested;
    const bool stopped = status.phase == Phase::paused;
    const bool failed = status.phase == Phase::failed;
    const bool finished = time && time->step == count;
    const bool day = time && time->mode == simulation::time::TimeMode::DayTime;
    if (day) {
        const auto boundary = simulation::time::deepTimeBoundary(count, count);
        if (boundary) {
            const auto elapsed = time->elapsedSeconds - boundary->elapsedSeconds;
            label(document, "goal", std::format("+{:.8g} s", elapsed.convert_to<double>()));
        }
    }
    show(document, "targetControls", !finished);
    show(document, "enterDayTime", finished && !day && stopped);
    show(document, "oneSecond", day && stopped);
    const bool canAdvance = time && !finished && stopped;
    label(document, "playback", waiting ? "Pausing…" : failed ? "Retry" : stopped ? "Resume" : "Pause");
    element(document, "playback").SetClass("inactive", waiting || (stopped && time && time->step >= status.targetStep));
    for (const auto* control : {"one", "two", "five"}) {
        element(document, control).SetClass("inactive", !canAdvance);
    }
    element(document, "runTo").SetClass("inactive", !canAdvance && !failed);
    label(document, "hint",
          !time                ? "Preparing the first complete state"
          : frame.view.section ? "Click to sample   /   L  Layer   /   S  Surface"
                               : "Drag to rotate   /   Scroll to zoom   /   Click to inspect");
}
} // namespace

void DiagnosticHud::updateLayout() {
    auto& document = *document_;
    const auto viewport = planetViewport();
    const float width = static_cast<float>(viewportWidthPixels_) / displayDensityScale_;
    document.SetClass("narrow", width < 768);
    document.SetClass("compact", viewportHeightPixels_ / displayDensityScale_ < 610);
    document.SetClass("medium", width < 1090);
    auto& stage = element(document, "stage");
    stage.SetProperty("top", std::format("{}px", viewport.y));
    stage.SetProperty("width", std::format("{}px", viewport.w));
    stage.SetProperty("height", std::format("{}px", viewport.h));
    // On square and portrait views keep the scale away from the selectable material.
    auto& legend = element(document, "legend");
    auto& owner =
        inspectorVisible_ && viewport.w < 840 * displayDensityScale_ ? element(document, "inspection") : stage;
    if (legend.GetParentNode() != &owner) {
        auto* next = &owner == &stage ? &element(document, "feedback") : &element(document, "depthControls");
        owner.InsertBefore(legend.GetParentNode()->RemoveChild(&legend), next);
    }
    show(document, "actions", interactive_);
    show(document, "setup", setupVisible_);
    show(document, "guide", helpVisible_);
    show(document, "shade", helpVisible_);
    show(document, "newPlanet", !setupVisible_);
    show(document, "identity", !setupVisible_ && displayedRun_);
    show(document, "stage", !setupVisible_);
    show(document, "waiting", !globeAvailable_);
    show(document, "navigation", globeAvailable_ && interactive_);
    show(document, "timeline", !setupVisible_ && displayedRun_);
    show(document, "transport", interactive_);
    show(document, "details", inspectorVisible_ && !helpVisible_ && !setupVisible_);
    show(document, "setupSystem", inspectorVisible_ && !helpVisible_ && !displayedRun_);
    element(document, "guide").SetClass("setupDetails", setupVisible_);
    show(document, "inspection", globeAvailable_);
    show(document, "inspect", !setupVisible_ || !displayedRun_);
    element(document, "details").SetClass("setupDetails", !displayedRun_);
    element(document, "inspect").SetClass("chosen", inspectorVisible_ && !helpVisible_);
    element(document, "help").SetClass("chosen", helpVisible_);
    label(document, "inspect", globeAvailable_ ? "Inspector   [I]" : "System   [I]");
    if (!globeAvailable_) {
        show(document, "legend", false);
    }
}

void DiagnosticHud::showInspector(bool visible) {
    restoreInspector_ = false;
    inspectorVisible_ = visible;
    showHelp(false);
}

void DiagnosticHud::showSetup(bool visible) {
    if (visible && planet_) {
        openForm(*document_, planet_->read().configuration, displayedRun_ != 0);
    }
    setupVisible_ = visible;
    showHelp(false);
}

void DiagnosticHud::showHelp(bool visible) {
    dragOrigin_.reset();
    document_->Focus();
    helpVisible_ = visible;
    if (helpVisible_ || (setupVisible_ && displayedRun_)) {
        restoreInspector_ = restoreInspector_ || inspectorVisible_;
        inspectorVisible_ = false;
    } else if (restoreInspector_) {
        inspectorVisible_ = true;
        restoreInspector_ = false;
    }
    if (planet_) {
        planet_->showInspector(inspectorVisible_);
    }
    updateLayout();
}

void DiagnosticHud::updateFeedback() {
    std::string message = feedback_;
    if (!calculationError_.empty() && calculationError_ != feedback_) {
        if (!message.empty()) {
            message += "  ·  ";
        }
        message += calculationError_;
    }
    show(*document_, "feedback", !message.empty());
    label(*document_, "feedback", message);
}

void DiagnosticHud::updatePlanet(const PlanetFrame& frame) {
    const auto& status = frame.status;
    if (displayedRun_ != status.runIdentity) {
        displayedRun_ = status.runIdentity;
        displayedTarget_.reset();
        field(*document_, "depth").SetValue("");
        element(*document_, "details").SetScrollTop(0);
        feedback_.clear();
        restoreInspector_ = false;
        inspectorVisible_ = frame.inspectorVisible;
        showSetup(false);
    }
    // An explicit inspector request from local control supersedes a covering overlay.
    if (frame.inspectorVisible && (helpVisible_ || (setupVisible_ && displayedRun_))) {
        setupVisible_ = !displayedRun_;
        showInspector(true);
    }
    const bool available = status.snapshot != nullptr;
    if (inspectorVisible_ != frame.inspectorVisible || globeAvailable_ != available) {
        inspectorVisible_ = frame.inspectorVisible;
        globeAvailable_ = available;
        updateLayout();
    }
    if (!displayedRun_) {
        return;
    }
    auto& document = *document_;
    calculationError_ = status.error;
    updateFeedback();
    label(document, "identity",
          available ? std::format("Seed {}   /   {} volumes", status.configuration.seed,
                                  status.snapshot->sample->matter->fields->extents.size())
                    : std::format("Seed {}", status.configuration.seed));
    if (displayedTarget_ != status.targetStep) {
        field(document, "destination").SetValue(std::to_string(status.targetStep));
        displayedTarget_ = status.targetStep;
    }
    displayTimeline(document, frame);
    if (!available) {
        label(document, "status", phaseLabel(status));
        label(document, "reason", "No committed planet yet.");
        return;
    }
    const bool section = frame.projection && frame.projection->section;
    show(document, "daylight", !section);
    element(document, "daylight").SetClass("chosen", frame.view.daylight);
    show(document, "legend", section);
    if (section) {
        displayScale(document, *frame.projection, frame.selection);
    }
    if (inspectorVisible_) {
        displayInspector(document, frame, interactive_);
    }
}
} // namespace derivean::application::ui
