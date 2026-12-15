#include "planet/service/PlanetControl.hpp"
#include "ui/map/fn/MapPresentation.hpp"
#include "ui/map/fn/ReleasePointer.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/LocalTerrainPresentation.hpp"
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
    element(document, "elapsed").SetProperty("width", time ? percentage(time->step, count) : "0%");
    element(document, "timeline").SetClass("long", count > 99999999);
    const bool waiting = status.phase == Phase::pauseRequested;
    const bool stopped = status.phase == Phase::paused;
    const bool failed = status.phase == Phase::failed;
    const bool finished = time && time->step == count;
    const bool day = time && time->mode == simulation::time::TimeMode::DayTime;
    if (day) {
        const auto boundary = simulation::time::deepTimeBoundary(count, count).value();
        const simulation::time::ExactSeconds elapsed = time->elapsedSeconds - boundary.elapsedSeconds;
        // A second is smaller than the precision of a floating-point age at the Deep Time boundary.
        label(document, "age", ageLabel(engine::planetRun::ageYears(boundary)));
        const auto seconds = elapsed.str();
        label(document, "goal",
              seconds.size() <= 21 ? "+" + seconds + " s" : std::format("+≈{:.10g} s", elapsed.convert_to<double>()));
    } else {
        label(document, "age", time ? ageLabel(engine::planetRun::ageYears(*time)) : "Age pending");
        label(document, "goal", std::format("Target {}", status.targetStep));
    }
    show(document, "targetControls", !finished);
    show(document, "enterDayTime", finished && !day && stopped);
    show(document, "oneSecond", day && (stopped || failed));
    const bool canAdvance = time && !finished && stopped;
    label(document, "playback", waiting ? "Pausing…" : failed ? "Retry" : stopped ? "Resume" : "Pause");
    element(document, "playback").SetClass("inactive", waiting || (stopped && time && time->step >= status.targetStep));
    for (const auto* control : {"one", "two", "five"}) {
        element(document, control).SetClass("inactive", !canAdvance);
    }
    element(document, "runTo").SetClass("inactive", !canAdvance && !failed);
    label(document, "hint",
          !time                                              ? "Preparing the first complete state"
          : frame.localTerrain && frame.localTerrain->flight ? "I  Close inspector   /   Tab  Map   /   F1  Help"
          : frame.localTerrain                               ? "Tab  Map   /   Shift + drag to pan"
          : frame.mapObserver                                ? "Tab  Return   /   Click to inspect"
          : frame.view.selection                             ? "F  Fly   /   V  Local terrain   /   Click to inspect"
          : frame.view.section ? "Click to sample   /   L  Layer   /   S  Surface"
                               : "Drag to rotate   /   Scroll to zoom   /   Click to inspect");
}
} // namespace

bool DiagnosticHud::expireFlightFeedback(std::uint64_t nowMilliseconds) {
    if (!flightFeedbackDeadline_ || nowMilliseconds < flightFeedbackDeadline_) {
        return false;
    }
    flightFeedbackDeadline_ = 0;
    feedback_.clear();
    show(*document_, "feedback", false);
    return true;
}

void DiagnosticHud::updateFeedback() {
    std::string message = feedback_;
    if (planet_ && !planet_->flightError().empty()) {
        message += (message.empty() ? "" : "  ·  ") + planet_->flightError();
    }
    if (planet_ && message.empty() && planet_->surfaceFlight()) {
        const auto& flight = *planet_->surfaceFlight();
        message = flight.source && !flight.arrival ? "Preparing destination…" : flight.error;
    }
    if (!calculationError_.empty() && calculationError_ != feedback_) {
        if (!message.empty()) {
            message += "  ·  ";
        }
        message += calculationError_;
    }
    const bool flying = flightVisible_ && !inspectorVisible_ && !helpVisible_ && !setupVisible_;
    if (!flying || message.empty()) {
        flightFeedbackDeadline_ = 0;
        lastFlightFeedback_.clear();
    } else if (message != lastFlightFeedback_) {
        // Streaming and camera redraws must not keep the same refusal on screen indefinitely.
        lastFlightFeedback_ = message;
        flightFeedbackDeadline_ = SDL_GetTicks() + 3500;
    }
    show(*document_, "feedback", !message.empty() && (!flying || flightFeedbackDeadline_));
    label(*document_, "feedback", message);
}

void DiagnosticHud::updatePlanet(const PlanetFrame& frame) {
    const auto& status = frame.status;
    const bool runChanged = displayedRun_ != status.runIdentity;
    if (runChanged) {
        displayedRun_ = status.runIdentity;
        displayedTarget_.reset();
        field(*document_, "depth").SetValue("");
        element(*document_, "details").SetScrollTop(0);
        feedback_.clear();
        if (interactive_) {
            openForm(*document_, status.configuration, displayedRun_ != 0);
        }
        showSetup(false);
    }
    const bool available = status.snapshot != nullptr;
    // The form and guide cover the inspector without changing its requested state.
    const bool requested = planet_ && helpVisible_ ? planet_->inspectorVisible() : frame.inspectorVisible;
    const bool localTerrain = available && frame.localTerrain != nullptr;
    const bool flight = localTerrain && frame.localTerrain->flight.has_value();
    // A new local XYZ starts a separate map visit even if the run and original section stay the same.
    if (runChanged || (!localTerrain && !frame.mapObserver) ||
        (localTerrain && depthVisit_ != frame.localTerrain->selectionIdentity)) {
        inactiveDepth_.clear();
        mapDepthActive_ = false;
        depthVisit_ = localTerrain ? std::optional{frame.localTerrain->selectionIdentity} : std::nullopt;
    }
    if (frame.mapObserver.has_value() != mapDepthActive_) {
        auto& depth = field(*document_, "depth");
        depth.SetValue(std::exchange(inactiveDepth_, depth.GetValue()));
        mapDepthActive_ = frame.mapObserver.has_value();
    }
    if (localTerrainVisible_ != localTerrain || runChanged) {
        releasePointer(*context_);
        dragOrigin_.reset();
    }
    if (inspectorVisible_ != requested || globeAvailable_ != available || localTerrainVisible_ != localTerrain ||
        flightVisible_ != flight || runChanged || !available) {
        flightVisible_ = flight;
        inspectorVisible_ = requested;
        globeAvailable_ = available;
        localTerrainVisible_ = localTerrain;
        updateLayout();
    }
    updateStorage(frame, runChanged);
    displayMap(*document_, frame);
    if (!displayedRun_) {
        return;
    }
    auto& document = *document_;
    calculationError_ = status.error;
    if (flight && frame.localTerrain->flightTerrain && !frame.localTerrain->error.empty()) {
        if (!calculationError_.empty()) {
            calculationError_ += "  ·  ";
        }
        calculationError_ += frame.localTerrain->error;
    }
    updateFeedback();
    label(document, "identity",
          available ? std::format("Seed {}   /   {} active volumes", status.configuration.seed,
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
    const bool section = !localTerrain && frame.projection && frame.projection->section;
    if (!frame.mapObserver) {
        displayLocalTerrain(document, frame);
    }
    if (flight && !setupVisible_) {
        const auto& terrain = *frame.localTerrain;
        show(document, "launch", !terrain.flightTerrain && !helpVisible_ && !inspectorVisible_);
        label(document, "launchStatus", terrain.error.empty() ? "Preparing terrain…" : terrain.error);
    } else {
        label(document, "launchStatus", "Building planet…");
    }
    show(document, "enterFlight", !localTerrain && !frame.mapObserver);
    show(document, "zoomIn", !flight);
    show(document, "zoomOut", !flight);
    show(document, "resetView", !localTerrain);
    show(document, "daylight", !section);
    element(document, "daylight").SetClass("chosen", localTerrain ? frame.localTerrain->daylight : frame.view.daylight);
    show(document, "legend", section);
    if (section) {
        displayScale(document, *frame.projection, frame.selection);
    }
    if (inspectorVisible_) {
        displayInspector(document, frame, interactive_);
    }
}
} // namespace derivean::application::ui
