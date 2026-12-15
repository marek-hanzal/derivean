#include "planet/service/PlanetControl.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "voxel-view/fn/VoxelView.hpp"

namespace derivean::application {
namespace {
bool idleBoundary(const engine::planetRun::Status& status) {
    using engine::planetRun::Phase;
    // A replacement Day Time interval starts at the same commit that survived the failure.
    return status.snapshot && (status.phase == Phase::paused ||
                               (status.phase == Phase::failed &&
                                status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime));
}

// Only the desktop thread issues commands. After this one locked observation the worker cannot
// leave an idle boundary on its own, even if an earlier jump completed during command parsing.
bool matchesBoundary(const engine::planetRun::Status& status, std::uint64_t runIdentity, std::uint64_t revision) {
    return idleBoundary(status) && status.runIdentity == runIdentity &&
           status.snapshot->sample->matter->fields->revision == revision;
}

bool matchesScreen(const PlanetFrame* frame, const engine::planetRun::Status& status) {
    return frame && idleBoundary(status) && frame->status.phase == status.phase &&
           frame->status.runIdentity == status.runIdentity && frame->status.snapshot == status.snapshot;
}
} // namespace

PlanetControl::Result PlanetControl::start(engine::planetRun::Configuration configuration) {
    // The form and MCP can both supply signed zero for the same unmixed setup.
    if (configuration.mixingAmplitude == 0) {
        configuration.mixingAmplitude = 0;
    }
    auto result = run_.start(configuration);
    if (result) {
        resetView(read().runIdentity);
    }
    return result;
}

PlanetControl::Result PlanetControl::advance(const engine::planetRun::StepInput& steps) {
    if (!matchesScreen(presented(), read())) {
        return std::unexpected("Wait for a paused planet on screen.");
    }
    return run_.advance(steps);
}

PlanetControl::Result PlanetControl::advance(const engine::planetRun::StepInput& steps, std::uint64_t runIdentity,
                                             std::uint64_t revision) {
    if (!matchesBoundary(read(), runIdentity, revision)) {
        return std::unexpected("The requested planet boundary is no longer paused. Read the current step.");
    }
    return run_.advance(steps);
}

PlanetControl::Result PlanetControl::runTo(const engine::planetRun::StepInput& targetStep) {
    return run_.runTo(targetStep);
}

PlanetControl::Result PlanetControl::pause() {
    return run_.pause();
}

PlanetControl::Result PlanetControl::resume() {
    return run_.resume();
}

PlanetControl::Result PlanetControl::enterDayTime() {
    return run_.enterDayTime();
}

PlanetControl::Result PlanetControl::advanceDayTime(simulation::time::ExactSeconds durationSeconds) {
    if (!matchesScreen(presented(), read())) {
        return std::unexpected("Wait for the current idle Day Time boundary on screen.");
    }
    return run_.advanceDayTime(std::move(durationSeconds));
}

PlanetControl::Result PlanetControl::advanceDayTime(simulation::time::ExactSeconds durationSeconds,
                                                    std::uint64_t runIdentity, std::uint64_t revision) {
    if (!matchesBoundary(read(), runIdentity, revision)) {
        return std::unexpected("The requested planet boundary is no longer available. Read the current step.");
    }
    return run_.advanceDayTime(std::move(durationSeconds));
}

engine::planetRun::Status PlanetControl::read() const {
    return run_.read();
}

void PlanetControl::resetView(std::uint64_t runIdentity) {
    viewRunIdentity_ = runIdentity;
    playPending_ = false;
    flightError_.clear();
    surfaceFlight_.reset();
    flight_.reset();
    localTerrain_.reset();
    if (mapActive()) {
        inspectorVisible_ = map_.inactiveInspectorVisible;
    }
    map_ = {};
    view_ = {};
    helpVisible_ = false;
    prepared_.reset();
    submitted_.reset();
    planetVisible_ = false;
}

engine::planetView::View PlanetControl::view() const {
    return view_;
}

void PlanetControl::showInspector(bool visible) {
    auto& preference = flightActive() ? flightInspectorVisible_ : inspectorVisible_;
    if (preference != visible) {
        rejectSurfaceFlight("The flight viewport changed.");
        preference = visible;
        prepared_.reset();
    }
}

bool PlanetControl::inspectorVisible() const {
    return flightActive() ? flightInspectorVisible_ : inspectorVisible_;
}

PlanetControl::Result PlanetControl::setSection(double angleRadians) {
    if (localTerrainActive()) {
        return std::unexpected("Return to the globe or cut to change the section.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    auto section = engine::planetView::makeSection(planetSource(*status.snapshot), view_, angleRadians);
    if (!section) {
        return std::unexpected(section.error());
    }
    flightError_.clear();
    rejectSurfaceFlight("The map changed to a section.");
    // A drag can deliver many valid angles before one draw. Project and measure only the final angle.
    view_.section = *section;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setDepth(double depthMeters) {
    if (localTerrainActive()) {
        return std::unexpected("Return to the globe or cut to change the inspection depth.");
    }
    const auto status = read();
    if (!status.snapshot || !view_.selection) {
        return std::unexpected("Select a location on the planet first.");
    }
    auto selection = engine::planetView::atDepth(planetSource(*status.snapshot), *view_.selection, depthMeters);
    if (!selection) {
        return std::unexpected(selection.error());
    }
    auto next = view_;
    next.selection = *selection;
    return setView(std::move(next), status.snapshot);
}

PlanetControl::Result PlanetControl::pickPixel(double horizontal, double vertical) {
    const auto* frame = presented();
    if (!frame || (!frame->projection && !frame->localTerrain)) {
        return std::unexpected("No planet on screen.");
    }
    const auto viewport = frame->viewport;
    const auto column = horizontal - viewport.x;
    const auto row = vertical - viewport.y;
    if (frame->localTerrain) {
        const auto& local = frame->localTerrain;
        if (local->flight) {
            const auto& flight = *local->flight;
            if (!frame->status.snapshot ||
                flight.revision != engine::planetRun::describeRevision(*frame->status.snapshot) ||
                !(column >= 0 && column < flight.viewport.widthPixels && row >= 0 &&
                  row < flight.viewport.heightPixels)) {
                return std::unexpected("The pixel is outside the displayed flight view.");
            }
            return pickLocalTerrainRay(local, engine::camera::pixelRay(flight, static_cast<std::uint32_t>(column),
                                                                       static_cast<std::uint32_t>(row)));
        }
        if (!local->projection) {
            return std::unexpected("Local terrain is unavailable.");
        }
        if (!(column >= 0 && column < viewport.w && row >= 0 && row < viewport.h)) {
            return std::unexpected("The pixel is outside the local viewport.");
        }
        return pickLocalTerrainRay(local,
                                   engine::voxelView::pixelRay(*local->projection, static_cast<std::uint32_t>(column),
                                                               static_cast<std::uint32_t>(row)));
    }
    return pick(column / viewport.w, row / viewport.h);
}

PlanetControl::Result PlanetControl::pick(double horizontal, double vertical) {
    // Both the fixed position and its original material come from the image the player saw.
    const auto* frame = presented();
    if (frame && frame->localTerrain) {
        return pickLocalTerrainFrame(frame->localTerrain, horizontal, vertical);
    }
    if (!frame || !frame->projection) {
        return std::unexpected("No planet on screen.");
    }
    auto selection = engine::planetView::pick(planetSource(*frame->status.snapshot), frame->view, frame->aspectRatio,
                                              horizontal, vertical);
    if (!selection) {
        return std::unexpected(selection.error());
    }
    auto next = view_;
    next.selection = *selection;
    return setView(std::move(next), frame->status.snapshot);
}
} // namespace derivean::application
