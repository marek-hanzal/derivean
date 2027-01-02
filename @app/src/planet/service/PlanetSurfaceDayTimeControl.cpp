#include "planet/fn/SurfaceDayTimeJumpPresets.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-session/fn/AdvanceSurfaceTimeTransition.hpp"
#include "surface-session/fn/BeginSurfaceTimeTransition.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <thread>
#include <utility>

namespace derivean::application {

PlanetControl::Result PlanetControl::stepSurfaceDayTimeJumpPreset(int deltaSteps) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    const std::size_t nextIndex = stepSurfaceDayTimeJumpPresetIndex(surface.dayTimeJumpPresetIndex, deltaSteps);
    if (nextIndex != surface.dayTimeJumpPresetIndex) {
        surface.dayTimeJumpPresetIndex = nextIndex;
        surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
        invalidatePreparedFrame();
    }
    return {};
}

bool PlanetControl::hasPendingSurfaceTimeTransition() const noexcept {
    return surfaceSession_.pendingTimeTransition.isActive();
}

std::optional<std::string> PlanetControl::takePendingSurfaceTimeTransitionError() {
    auto error = std::move(surfaceSession_.pendingTimeTransitionError);
    surfaceSession_.pendingTimeTransitionError.reset();
    return error;
}

void PlanetControl::cancelPendingSurfaceTimeTransition() noexcept {
    surfaceSession_.pendingTimeTransition = {};
    surfaceSession_.pendingTimeTransitionError.reset();
}

PlanetControl::Result PlanetControl::finalizePendingDayTimeJump(const engine::planetRun::Snapshot& snapshot,
                                                                double targetSubSecondRemainder) {
    auto& surface = surfaceSession_.surface;
    cancelAsynchronousSurfaceFlowCatchUp();
    if (!surfaceFlow_.store) {
        surfaceFlow_.store = std::make_unique<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>();
    }
    // Preserve resident shallow-water waves, tsunami, emergent fissure melt, and accreted solid beds across Day-Time
    // advances on the same geological epoch while rebasing astronomical clocks to the carried sub-second remainder
    // and keeping localSurfacePhysicsElapsedSeconds monotonically aligned with the flow store.
    const auto synchronizationResult = engine::surfaceFlowPatch::synchronizePersistentSurfaceFlowStoreForSnapshot(
        *surfaceFlow_.store, snapshot, targetSubSecondRemainder);
    surface.localElapsedSeconds = targetSubSecondRemainder;
    surface.localSurfacePhysicsElapsedSeconds =
        synchronizationResult ==
                engine::surfaceFlowPatch::PersistentSurfaceFlowSessionSynchronizationResult::ResetForGeologicalEpoch
            ? 0.0
            : std::max(0.0, surfaceFlow_.store->sessionElapsedSeconds);
    surface.seismicCameraDisplacementChartMeters = {0.0, 0.0, 0.0};
    synchronizeSurfaceWithSnapshot(snapshot);
    refreshSurfaceSelection(snapshot);
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
    return {};
}

bool PlanetControl::pollPendingSurfaceTimeTransition() {
    auto& request = surfaceSession_.pendingTimeTransition;
    if (!request.isActive()) {
        return false;
    }
    auto& surface = surfaceSession_.surface;
    if (request.kind == engine::surfaceSession::SurfaceTimeTransitionKind::DayTimeJump &&
        (!surface.active || surface.mapOverlayOpen)) {
        request = {};
        return true;
    }

    const auto synchronizeBeforeJump = [&](const engine::planetRun::Snapshot& snapshot) {
        if (!surface.relief || surface.relief->sourceRunIdentity != snapshot.runIdentity ||
            surface.relief->sourceMatterRevision != snapshot.revision()) {
            synchronizeSurfaceWithSnapshot(snapshot);
        }
    };
    const auto readLocalElapsedSeconds = [&]() noexcept {
        return surface.localElapsedSeconds;
    };

    auto stepped = engine::surfaceSession::advanceSurfaceTimeTransition(request, run_, surface.active,
                                                                        synchronizeBeforeJump, readLocalElapsedSeconds);
    if (stepped.failed) {
        if (request.kind == engine::surfaceSession::SurfaceTimeTransitionKind::WatchUpcomingBolide) {
            liveHazards_.cachedUpcomingBolide.reset();
        }
        surfaceSession_.pendingTimeTransitionError = std::move(stepped.errorMessage);
        request = {};
        return true;
    }
    if (!stepped.readyToFinalize) {
        return stepped.stateChanged;
    }

    const auto kind = request.kind;
    const double targetSubSecondRemainder = request.targetSubSecondRemainder;
    const auto forecast = request.bolideForecast;
    request = {};

    Result finalized{};
    if (kind == engine::surfaceSession::SurfaceTimeTransitionKind::DayTimeJump) {
        const auto status = read();
        if (!status.snapshot || status.snapshot->columns() == nullptr) {
            finalized = std::unexpected("No committed planet available after Day Time jump.");
        } else {
            finalized = finalizePendingDayTimeJump(*status.snapshot, targetSubSecondRemainder);
        }
    } else if (kind == engine::surfaceSession::SurfaceTimeTransitionKind::WatchUpcomingBolide && forecast.has_value()) {
        finalized = finalizePendingWatchBolide(*forecast, targetSubSecondRemainder);
    }
    if (!finalized) {
        surfaceSession_.pendingTimeTransitionError = std::move(finalized.error());
    }
    return true;
}

PlanetControl::Result PlanetControl::requestJumpSurfaceDayTime() {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || surface.mapOverlayOpen) {
        return std::unexpected("Not in active 3D surface mode.");
    }
    surfaceSession_.pendingTimeTransitionError.reset();
    const auto synchronizeBeforeJump = [&](const engine::planetRun::Snapshot& snapshot) {
        if (!surface.relief || surface.relief->sourceRunIdentity != snapshot.runIdentity ||
            surface.relief->sourceMatterRevision != snapshot.revision()) {
            synchronizeSurfaceWithSnapshot(snapshot);
        }
    };
    const auto readLocalElapsedSeconds = [&]() noexcept {
        return surface.localElapsedSeconds;
    };
    const std::int64_t jumpSeconds = surfaceDayTimeJumpSeconds(surface.dayTimeJumpPresetIndex);
    auto started = engine::surfaceSession::beginDayTimeJumpTransition(
        surfaceSession_.pendingTimeTransition, run_, jumpSeconds, synchronizeBeforeJump, readLocalElapsedSeconds);
    if (!started) {
        return std::unexpected(std::move(started.error()));
    }
    if (started->readyToFinalize) {
        static_cast<void>(pollPendingSurfaceTimeTransition());
        if (auto error = takePendingSurfaceTimeTransitionError(); error) {
            return std::unexpected(std::move(*error));
        }
    }
    return {};
}

PlanetControl::Result PlanetControl::waitForPendingSurfaceTimeTransition() {
    // Strictly for synchronous headless/MCP commands; interactive desktop UI drives pollBackgroundState() each frame.
    while (hasPendingSurfaceTimeTransition()) {
        static_cast<void>(pollPendingSurfaceTimeTransition());
        if (hasPendingSurfaceTimeTransition()) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
    }
    if (auto error = takePendingSurfaceTimeTransitionError(); error) {
        return std::unexpected(std::move(*error));
    }
    return {};
}

PlanetControl::Result PlanetControl::jumpSurfaceDayTime() {
    if (auto started = requestJumpSurfaceDayTime(); !started) {
        return started;
    }
    return waitForPendingSurfaceTimeTransition();
}

} // namespace derivean::application
