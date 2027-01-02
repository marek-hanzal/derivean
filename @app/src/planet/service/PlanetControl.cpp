// Cohesive PlanetControl core command and presentation-setting facade (322 lines).
#include "planet/service/PlanetControl.hpp"

#include "planet/fn/PlanetMapCacheOperations.hpp"
#include "planet/fn/PlanetViewport.hpp"
#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"

namespace derivean::application {

PlanetControl::PlanetControl() {
    static_cast<void>(::derivean::application::ensureInteractiveWorkQueue(surfaceFlow_.workQueue));
    auto recorder = storage_.checkpointRecorder;
    run_.setSnapshotCommittedObserver(
        [recorder = std::move(recorder)](std::uint64_t runIdentity,
                                         const engine::planetRun::Configuration& configuration,
                                         const std::shared_ptr<const engine::planetRun::Snapshot>& previousSnapshot,
                                         const std::shared_ptr<const engine::planetRun::Snapshot>& committedSnapshot) {
            recorder->onSnapshotCommitted(runIdentity, configuration, previousSnapshot, committedSnapshot);
        });
}

PlanetControl::Status PlanetControl::read() const {
    return run_.read();
}

std::uint64_t PlanetControl::pollBackgroundState() {
    const std::uint64_t runIdentity = read().runIdentity;
    if (runIdentity != viewport_.viewRunIdentity) {
        resetView(runIdentity);
    }
    static_cast<void>(pollPendingSurfaceTimeTransition());
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    return runIdentity;
}

std::shared_ptr<core::WorkQueue> PlanetControl::sharedInteractiveWorkQueue() {
    return ::derivean::application::ensureInteractiveWorkQueue(surfaceFlow_.workQueue);
}

core::WorkQueue* PlanetControl::ensureInteractiveWorkQueue() {
    return ::derivean::application::ensureInteractiveWorkQueue(surfaceFlow_.workQueue).get();
}

PlanetControl::Result PlanetControl::verifyBoundary(std::optional<std::uint64_t> runIdentity,
                                                    std::optional<std::uint64_t> revision) const {
    if (!runIdentity && !revision) {
        return {};
    }
    const auto status = read();
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No committed planet boundary available.");
    }
    if ((runIdentity && status.runIdentity != *runIdentity) || (revision && status.snapshot->revision() != *revision)) {
        return std::unexpected("The committed planet boundary changed before this step was requested.");
    }
    return {};
}

PlanetControl::Result PlanetControl::start(engine::planetRun::Configuration configuration) {
    auto started = run_.start(configuration);
    if (started) {
        const std::uint64_t newRunIdentity = read().runIdentity;
        storage_.checkpointRecorder->ensureFreshRunInitialized(newRunIdentity);
        resetView(newRunIdentity);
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
    viewport_.viewRunIdentity = runIdentity;
    viewport_.view = {};
    resetPlanetMapCache(mapCache_);
    liveHazards_.cachedBolideForecastRunIdentity = 0U;
    liveHazards_.cachedBolideForecastMatterRevision = 0U;
    liveHazards_.cachedBolideForecastTimestamp = {};
    liveHazards_.cachedUpcomingBolide.reset();
    liveHazards_.liveBolideSystem.reset();
    if (mapCache_.mapPreparationWorker) {
        mapCache_.mapPreparationWorker->cancelAndReset();
    }
    resetSurfaceState();
    retireOffMainThread(std::move(presentation_.prepared));
    retireOffMainThread(std::move(presentation_.submitted));
    retireOffMainThread(std::move(presentation_.cachedSelectionSnapshot));
    presentation_.cachedSelection.reset();
    presentation_.cachedSelectionReading.reset();
    presentation_.cachedSelectionUsedFullRelief = false;
    presentation_.cachedSelectionHadLiveFlow = false;
    presentation_.cachedSelectionLiveReliefRevision = 0U;
    presentation_.hasCachedMeanSurfaceTemperature = false;
    presentation_.hasCachedAtmosphereState = false;
    presentation_.hasCachedEarthshineState = false;
    presentation_.planetVisible = false;
}

void PlanetControl::invalidatePreparedFrame() noexcept {
    retireOffMainThread(std::move(presentation_.prepared));
}

void PlanetControl::retireOffMainThread(std::shared_ptr<const void> object) noexcept {
    retirePlanetMapCacheObject(mapCache_, std::move(object));
}

PlanetControl::Result PlanetControl::clearSelection() {
    if (viewport_.view.selection.has_value()) {
        viewport_.view.selection.reset();
        invalidatePreparedFrame();
    }
    return {};
}

PlanetControl::Result PlanetControl::setFastGenerationMode(bool enabled) {
    if (viewport_.fastGenerationMode != enabled) {
        viewport_.fastGenerationMode = enabled;
        invalidatePreparedFrame();
    }
    return {};
}

PlanetControl::Result PlanetControl::toggleFastGenerationMode() {
    return setFastGenerationMode(!viewport_.fastGenerationMode);
}

engine::planetView::View PlanetControl::view() const {
    return viewport_.view;
}

void PlanetControl::showInspector(bool visible) {
    if (viewport_.inspectorVisible != visible) {
        viewport_.inspectorVisible = visible;
        if (visible && surfaceSession_.surface.active) {
            if (const auto status = read(); status.snapshot) {
                refreshSurfaceSelection(*status.snapshot);
            }
        }
        invalidatePreparedFrame();
    }
}

bool PlanetControl::inspectorVisible() const {
    return viewport_.inspectorVisible;
}

void PlanetControl::setPerformanceOverlayVisible(bool visible) {
    if (viewport_.performanceOverlayVisible != visible) {
        viewport_.performanceOverlayVisible = visible;
        invalidatePreparedFrame();
    }
}

bool PlanetControl::performanceOverlayVisible() const {
    return viewport_.performanceOverlayVisible;
}

void PlanetControl::setClayGeometryMode(bool enabled) {
    if (viewport_.clayGeometryMode != enabled) {
        viewport_.clayGeometryMode = enabled;
        invalidatePreparedFrame();
    }
}

bool PlanetControl::clayGeometryMode() const {
    return viewport_.clayGeometryMode;
}

void PlanetControl::setTemporalResolutionMode(render::temporalSuperResolution::TemporalResolutionMode mode) {
    if (viewport_.presentation.temporalResolutionMode != mode) {
        viewport_.presentation.temporalResolutionMode = mode;
        invalidatePreparedFrame();
    }
}

render::temporalSuperResolution::TemporalResolutionMode PlanetControl::temporalResolutionMode() const noexcept {
    return viewport_.presentation.temporalResolutionMode;
}

void PlanetControl::setTemporalFixedRenderScale(float renderScale) {
    const float clampedScale = render::temporalSuperResolution::clampTemporalRenderScale(renderScale);
    if (viewport_.presentation.temporalFixedRenderScale != clampedScale) {
        viewport_.presentation.temporalFixedRenderScale = clampedScale;
        invalidatePreparedFrame();
    }
}

float PlanetControl::temporalFixedRenderScale() const noexcept {
    return viewport_.presentation.temporalFixedRenderScale;
}

void PlanetControl::cycleTemporalResolutionMode() {
    setTemporalResolutionMode(
        render::temporalSuperResolution::nextTemporalResolutionMode(viewport_.presentation.temporalResolutionMode));
}

void PlanetControl::setFramePacingPolicy(render::device::FramePacingPolicy policy) {
    if (viewport_.presentation.framePacingPolicy != policy) {
        viewport_.presentation.framePacingPolicy = policy;
        viewport_.framePacingTelemetry.policy = policy;
        invalidatePreparedFrame();
    }
}

render::device::FramePacingPolicy PlanetControl::framePacingPolicy() const noexcept {
    return viewport_.presentation.framePacingPolicy;
}

void PlanetControl::setQuietLaptopModeSetting(render::device::QuietLaptopModeSetting setting) {
    if (viewport_.presentation.quietLaptopModeSetting != setting) {
        viewport_.presentation.quietLaptopModeSetting = setting;
        viewport_.framePacingTelemetry.quietLaptopModeSetting = setting;
        invalidatePreparedFrame();
    }
}

render::device::QuietLaptopModeSetting PlanetControl::quietLaptopModeSetting() const noexcept {
    return viewport_.presentation.quietLaptopModeSetting;
}

void PlanetControl::setHighDynamicRangePreference(render::device::HighDynamicRangePreference preference) {
    if (viewport_.presentation.highDynamicRangePreference != preference) {
        viewport_.presentation.highDynamicRangePreference = preference;
        viewport_.displayOutputTelemetry.preference = preference;
        invalidatePreparedFrame();
    }
}

render::device::HighDynamicRangePreference PlanetControl::highDynamicRangePreference() const noexcept {
    return viewport_.presentation.highDynamicRangePreference;
}

void PlanetControl::setAudioEnabled(bool enabled) {
    if (viewport_.presentation.audioEnabled != enabled) {
        viewport_.presentation.audioEnabled = enabled;
        invalidatePreparedFrame();
    }
}

bool PlanetControl::audioEnabled() const noexcept {
    return viewport_.presentation.audioEnabled;
}

const PlanetPresentationPreferences& PlanetControl::presentationPreferences() const noexcept {
    return viewport_.presentation;
}

void PlanetControl::updateDesktopFramePacingTelemetry(const DesktopFramePacingTelemetry& telemetry) noexcept {
    viewport_.framePacingTelemetry = telemetry;
    viewport_.framePacingTelemetry.policy = viewport_.presentation.framePacingPolicy;
    viewport_.framePacingTelemetry.quietLaptopModeSetting = viewport_.presentation.quietLaptopModeSetting;
}

DesktopFramePacingTelemetry PlanetControl::desktopFramePacingTelemetry() const noexcept {
    return viewport_.framePacingTelemetry;
}

void PlanetControl::updateDesktopDisplayOutputTelemetry(const DesktopDisplayOutputTelemetry& telemetry) noexcept {
    viewport_.displayOutputTelemetry = telemetry;
    viewport_.displayOutputTelemetry.preference = viewport_.presentation.highDynamicRangePreference;
}

DesktopDisplayOutputTelemetry PlanetControl::desktopDisplayOutputTelemetry() const noexcept {
    return viewport_.displayOutputTelemetry;
}

void PlanetControl::updateFrameProfilerSnapshot(const engine::frameProfiler::FrameProfilerSnapshot& snapshot) noexcept {
    viewport_.frameProfilerSnapshot = snapshot;
}

engine::frameProfiler::FrameProfilerSnapshot PlanetControl::frameProfilerSnapshot() const noexcept {
    return viewport_.frameProfilerSnapshot;
}

SDL_Rect PlanetControl::currentPlanetViewport() const noexcept {
    const bool fullViewport = surfaceSession_.surface.active && !surfaceSession_.surface.mapOverlayOpen;
    return computePlanetViewport(viewport_.widthPixels, viewport_.heightPixels, viewport_.pixelDensity,
                                 viewport_.inspectorVisible || viewport_.guideVisible, fullViewport);
}

double PlanetControl::currentViewportAspectRatio() const noexcept {
    const SDL_Rect viewport = currentPlanetViewport();
    return viewport.h > 0 ? static_cast<double>(viewport.w) / static_cast<double>(viewport.h) : 1.6;
}

} // namespace derivean::application
