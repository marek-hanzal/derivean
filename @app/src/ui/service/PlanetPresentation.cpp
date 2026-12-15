#include "matter/fn/MaterialFields.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <format>

namespace derivean::application::ui {

void DiagnosticHud::updateFeedback() {
    const std::string& message = !feedback_.empty() ? feedback_ : calculationError_;
    show(*document_, "feedback", !message.empty());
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
            openForm(*document_, status.configuration, displayedRun_ != 0U);
        }
        showSetup(false);
    }
    const bool available = status.snapshot != nullptr;
    const bool requested = planet_ && helpVisible_ ? planet_->inspectorVisible() : frame.inspectorVisible;
    if (inspectorVisible_ != requested || globeAvailable_ != available || runChanged || !available) {
        inspectorVisible_ = requested;
        globeAvailable_ = available;
        updateLayout();
    }
    updateStorage(frame, runChanged);
    if (displayedRun_ == 0U) {
        return;
    }

    auto& document = *document_;
    calculationError_ = status.error;
    updateFeedback();

    if (available && status.snapshot->sample && status.snapshot->sample->matter &&
        status.snapshot->sample->matter->grid) {
        const auto& grid = *status.snapshot->sample->matter->grid;
        label(document, "identity",
              std::format("Seed {}   /   {} Voronoi cols · {} cells", status.configuration.seed, grid.totalCellCount,
                          world::cellCount(*status.snapshot->sample->matter->fields)));
    } else {
        label(document, "identity", std::format("Seed {}", status.configuration.seed));
    }

    if (displayedTarget_ != status.targetStep) {
        field(document, "destination").SetValue(std::to_string(status.targetStep));
        displayedTarget_ = status.targetStep;
    }
    displayTimeline(document, frame);
    if (!available) {
        label(document, "status", phaseLabel(status));
        label(document, "reason", "Building Voronoi planet…");
        return;
    }

    element(document, "daylight").SetClass("chosen", frame.view.daylight);
    element(document, "flatMap").SetClass("chosen", frame.view.flatMap);
    element(document, "grid").SetClass("chosen", frame.view.showGrid);
    displayScale(document, frame);
    if (inspectorVisible_) {
        displayInspector(document, frame, interactive_);
    }
}

} // namespace derivean::application::ui
