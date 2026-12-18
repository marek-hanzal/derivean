// Cohesive PlanetControl view & lifecycle operations (~340 lines): owns orbital/2:1 flat-map view edits,
// clamping, picking, landing delegation, and simulation stepping forwards.
#include "planet/service/PlanetControl.hpp"

#include "mcp/constant/PlanetLayers.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::application {

PlanetControl::PlanetControl() = default;

PlanetControl::Status PlanetControl::read() const {
    return run_.read();
}

std::uint64_t PlanetControl::pollBackgroundState() {
    const std::uint64_t runIdentity = read().runIdentity;
    if (runIdentity != viewRunIdentity_) {
        resetView(runIdentity);
    }
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    return runIdentity;
}

PlanetControl::Result PlanetControl::savePlanet(std::optional<std::string_view> /*slot*/) {
    return std::unexpected("Planet save/load is temporarily disabled while migrating to first-class history.");
}

PlanetControl::Result PlanetControl::loadPlanet(std::optional<std::string_view> /*slot*/) {
    return std::unexpected("Planet save/load is temporarily disabled while migrating to first-class history.");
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

PlanetControl::Result PlanetControl::returnToDeepTime() {
    return run_.returnToDeepTime();
}

PlanetControl::Result PlanetControl::advanceDayTime(simulation::time::ExactSeconds durationSeconds,
                                                    std::optional<std::uint64_t> runIdentity,
                                                    std::optional<std::uint64_t> revision) {
    if (auto valid = verifyBoundary(runIdentity, revision); !valid) {
        return valid;
    }
    return run_.advanceDayTime(durationSeconds);
}

void PlanetControl::resetView(std::uint64_t runIdentity) {
    viewRunIdentity_ = runIdentity;
    view_ = {};
    cachedMapRunIdentity_ = 0U;
    cachedMapRevision_ = 0U;
    cachedMapPublicationSerial_ = 0U;
    cachedSurfaceMap_.reset();
    cachedPointOfInterestRunIdentity_ = 0U;
    cachedPointOfInterestRevision_ = 0U;
    cachedPointOfInterestCatalog_.reset();
    cachedBolideForecastRunIdentity_ = 0U;
    cachedBolideForecastMatterRevision_ = 0U;
    cachedBolideForecastTimestamp_ = {};
    cachedUpcomingBolide_.reset();
    liveBolideSystem_.reset();
    if (mapPreparationWorker_) {
        mapPreparationWorker_->cancelAndReset();
    }
    resetSurfaceState();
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

SDL_Rect PlanetControl::currentPlanetViewport() const noexcept {
    const bool fullViewport = surface_.active && !surface_.mapOverlayOpen;
    return ui::planetViewport(widthPixels_, heightPixels_, pixelDensity_, inspectorVisible_ || guideVisible_,
                              fullViewport);
}

double PlanetControl::currentViewportAspectRatio() const noexcept {
    const SDL_Rect viewport = currentPlanetViewport();
    return viewport.h > 0 ? static_cast<double>(viewport.w) / static_cast<double>(viewport.h) : 1.6;
}

PlanetControl::Result PlanetControl::rotate(double deltaHorizontalRadians, double deltaVerticalRadians) {
    const bool savedOrbitalFlatMap = view_.flatMap;
    auto effectiveView = view_;
    effectiveView.flatMap = isFlatMapActive();
    effectiveView = engine::planetView::rotateView(effectiveView, deltaHorizontalRadians, deltaVerticalRadians,
                                                   currentViewportAspectRatio());
    effectiveView.flatMap = savedOrbitalFlatMap;
    view_ = effectiveView;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::panFlatMapPixels(double deltaHorizontalPixels, double deltaVerticalPixels) {
    if (!std::isfinite(deltaHorizontalPixels) || !std::isfinite(deltaVerticalPixels)) {
        return std::unexpected("Map pan delta must be finite.");
    }
    const SDL_Rect viewport = currentPlanetViewport();
    const double viewportWidth = static_cast<double>(std::max(1, viewport.w));
    const double viewportHeight = static_cast<double>(std::max(1, viewport.h));
    const double aspectRatio = viewportWidth / viewportHeight;
    const double horizontalClipDelta = 2.0 * deltaHorizontalPixels / viewportWidth;
    const double verticalClipDelta = -2.0 * deltaVerticalPixels / viewportHeight;
    view_ = engine::planetView::panFlatMapView(view_, aspectRatio, horizontalClipDelta, verticalClipDelta);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::zoom(double factor) {
    const bool savedOrbitalFlatMap = view_.flatMap;
    auto effectiveView = view_;
    effectiveView.flatMap = isFlatMapActive();
    effectiveView = engine::planetView::zoomView(effectiveView, factor, currentViewportAspectRatio());
    effectiveView.flatMap = savedOrbitalFlatMap;
    view_ = effectiveView;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::resetCamera() {
    view_ = engine::planetView::resetViewCamera(view_);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setDaylight(bool daylight) {
    view_.daylight = daylight;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setFlatMap(bool enabled) {
    const bool wasFlatMap = view_.flatMap;
    view_.flatMap = enabled;
    if (enabled) {
        view_ = engine::planetView::clampFlatMapView(view_, currentViewportAspectRatio());
    } else if (wasFlatMap) {
        view_ = engine::planetView::setViewSphericalAngles(view_, -view_.flatCenterLongitudeRadians,
                                                           view_.flatCenterLatitudeRadians);
    }
    if (surface_.active && surface_.mapOverlayOpen) {
        surface_.flatMap = enabled;
        ++surfaceRevision_;
    }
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
    for (std::size_t index = 0U; index < planetLayers.size(); ++index) {
        if (planetLayers[index].first == view_.layer) {
            return setLayer(planetLayers[(index + 1U) % planetLayers.size()].first);
        }
    }
    return setLayer(engine::planetView::Layer::natural);
}

PlanetControl::Result PlanetControl::setVectorOverlay(engine::planetView::VectorOverlayMode vectorOverlay) {
    view_.vectorOverlay = vectorOverlay;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::cycleVectorOverlay() {
    for (std::size_t index = 0U; index < planetVectorOverlays.size(); ++index) {
        if (planetVectorOverlays[index].first == view_.vectorOverlay) {
            return setVectorOverlay(planetVectorOverlays[(index + 1U) % planetVectorOverlays.size()].first);
        }
    }
    return setVectorOverlay(engine::planetView::VectorOverlayMode::None);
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

PlanetControl::Result PlanetControl::selectPosition(core::Vector3Double positionMeters) {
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
    const double aspect = prepared_ ? prepared_->aspectRatio : currentViewportAspectRatio();
    auto effectiveView = view_;
    effectiveView.flatMap = isFlatMapActive();
    auto selected = engine::planetView::pickScreen(*status.snapshot, effectiveView, aspect, normalizedHorizontal,
                                                   normalizedVertical);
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

PlanetControl::Result PlanetControl::landAtPixel(double horizontal, double vertical) {
    if (auto picked = pickPixel(horizontal, vertical); !picked) {
        return picked;
    }
    if (!view_.selection) {
        return std::unexpected("No planet surface under the selected screen coordinate");
    }
    return enterLocalSurface(view_.selection->surfaceDirectionUnit);
}

PlanetControl::Result PlanetControl::applyView(engine::planetView::View nextView) {
    view_ = engine::planetView::clampFlatMapView(nextView, currentViewportAspectRatio());
    if (surface_.active && surface_.mapOverlayOpen) {
        surface_.flatMap = view_.flatMap;
        ++surfaceRevision_;
    }
    prepared_.reset();
    return {};
}

} // namespace derivean::application
