#include "planet/service/PlanetControl.hpp"

#include <array>
#include <cmath>
#include <utility>

namespace derivean::application {
namespace {

constexpr std::array<engine::planetView::Layer, 7> orderedLayers{{
    engine::planetView::Layer::natural,
    engine::planetView::Layer::temperature,
    engine::planetView::Layer::iron,
    engine::planetView::Layer::pressure,
    engine::planetView::Layer::density,
    engine::planetView::Layer::liquid,
    engine::planetView::Layer::gravity,
}};

} // namespace

PlanetControl::Status PlanetControl::read() const {
    return run_.read();
}

PlanetControl::Result PlanetControl::verifyBoundary(std::optional<std::uint64_t> runIdentity,
                                                    std::optional<std::uint64_t> revision) const {
    if (!runIdentity && !revision) {
        return {};
    }
    const auto status = read();
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter ||
        !status.snapshot->sample->matter->fields) {
        return std::unexpected("No committed planet boundary available.");
    }
    if ((runIdentity && status.runIdentity != *runIdentity) ||
        (revision && status.snapshot->sample->matter->fields->revision != *revision)) {
        return std::unexpected("The committed planet boundary changed before this step was requested.");
    }
    return {};
}

PlanetControl::Result PlanetControl::start(engine::planetRun::Configuration configuration) {
    auto started = run_.start(configuration);
    if (started) {
        resetView(read().runIdentity);
    }
    return started;
}

PlanetControl::Result PlanetControl::advance(engine::planetRun::StepInput steps,
                                             std::optional<std::uint64_t> runIdentity,
                                             std::optional<std::uint64_t> revision) {
    if (auto valid = verifyBoundary(runIdentity, revision); !valid) {
        return valid;
    }
    return run_.advance(steps);
}

PlanetControl::Result PlanetControl::runTo(engine::planetRun::StepInput targetStep) {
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

PlanetControl::Result PlanetControl::advanceDayTime(simulation::time::ExactSeconds durationSeconds,
                                                    std::optional<std::uint64_t> runIdentity,
                                                    std::optional<std::uint64_t> revision) {
    if (auto valid = verifyBoundary(runIdentity, revision); !valid) {
        return valid;
    }
    return run_.advanceDayTime(std::move(durationSeconds));
}

void PlanetControl::resetView(std::uint64_t runIdentity) {
    viewRunIdentity_ = runIdentity;
    view_ = {};
    cachedMapRunIdentity_ = 0U;
    cachedMapRevision_ = 0U;
    cachedSurfaceMap_.reset();
    prepared_.reset();
    submitted_.reset();
    planetVisible_ = false;
}

engine::planetView::View PlanetControl::view() const {
    return view_;
}

void PlanetControl::showInspector(bool visible) {
    if (inspectorVisible_ != visible) {
        inspectorVisible_ = visible;
        prepared_.reset();
    }
}

bool PlanetControl::inspectorVisible() const {
    return inspectorVisible_;
}

PlanetControl::Result PlanetControl::rotate(double deltaLongitudeRadians, double deltaLatitudeRadians) {
    view_ = engine::planetView::rotateView(view_, deltaLongitudeRadians, deltaLatitudeRadians);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::zoom(double factor) {
    view_ = engine::planetView::zoomView(view_, factor);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::resetCamera() {
    const auto selection = view_.selection;
    const auto layer = view_.layer;
    const bool grid = view_.showGrid;
    const bool flatMap = view_.flatMap;
    view_ = {};
    view_.selection = selection;
    view_.layer = layer;
    view_.showGrid = grid;
    view_.flatMap = flatMap;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setDaylight(bool daylight) {
    view_.daylight = daylight;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setFlatMap(bool enabled) {
    view_.flatMap = enabled;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::toggleFlatMap() {
    return setFlatMap(!view_.flatMap);
}

PlanetControl::Result PlanetControl::setShowGrid(bool showGrid) {
    view_.showGrid = showGrid;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::toggleShowGrid() {
    return setShowGrid(!view_.showGrid);
}

PlanetControl::Result PlanetControl::setLayer(engine::planetView::Layer layer) {
    view_.layer = layer;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::cycleLayer() {
    for (std::size_t index = 0U; index < orderedLayers.size(); ++index) {
        if (orderedLayers[index] == view_.layer) {
            return setLayer(orderedLayers[(index + 1U) % orderedLayers.size()]);
        }
    }
    return setLayer(engine::planetView::Layer::natural);
}

PlanetControl::Result PlanetControl::setDepth(double depthMeters) {
    const auto status = read();
    if (!status.snapshot || !view_.selection) {
        return std::unexpected("Select a location on the planet first.");
    }
    auto selected = engine::planetView::selectAtDepth(*status.snapshot, *view_.selection, depthMeters);
    if (!selected) {
        return std::unexpected(std::move(selected.error()));
    }
    view_.selection = *selected;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::selectPosition(world::Vector3Double positionMeters) {
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    auto selected = engine::planetView::selectAtPosition(*status.snapshot, positionMeters);
    if (!selected) {
        return std::unexpected(std::move(selected.error()));
    }
    view_.selection = *selected;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::pick(double normalizedHorizontal, double normalizedVertical) {
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet on screen.");
    }
    const double aspect = prepared_ ? prepared_->aspectRatio
                                    : (heightPixels_ > 0U ? static_cast<double>(widthPixels_) / heightPixels_ : 1.6);
    auto selected =
        engine::planetView::pickScreen(*status.snapshot, view_, aspect, normalizedHorizontal, normalizedVertical);
    if (!selected) {
        return std::unexpected(std::move(selected.error()));
    }
    view_.selection = *selected;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::pickPixel(double horizontal, double vertical) {
    const auto* frame = presented();
    if (!frame) {
        frame = prepared_.get();
    }
    if (!frame || frame->viewport.w <= 0 || frame->viewport.h <= 0) {
        return std::unexpected("No planet on screen.");
    }
    const double normalizedX = (horizontal - static_cast<double>(frame->viewport.x)) / frame->viewport.w;
    const double normalizedY = (vertical - static_cast<double>(frame->viewport.y)) / frame->viewport.h;
    if (!(normalizedX >= 0.0 && normalizedX <= 1.0 && normalizedY >= 0.0 && normalizedY <= 1.0)) {
        return std::unexpected("The pixel is outside the planet viewport.");
    }
    return pick(normalizedX, normalizedY);
}

PlanetControl::Result PlanetControl::applyView(engine::planetView::View nextView) {
    view_ = std::move(nextView);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::enterLocalSurface() const {
    return std::unexpected("3D surface landing arrives in Step 5.");
}

} // namespace derivean::application
