#include "planet/fn/SurfaceDayTimeJumpPresets.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <memory>
#include <thread>

namespace derivean::application {
namespace {

[[nodiscard]] constexpr bool isActivePlanetRunPhase(engine::planetRun::Phase phase) noexcept {
    return phase == engine::planetRun::Phase::running || phase == engine::planetRun::Phase::pauseRequested;
}

} // namespace

PlanetControl::Result PlanetControl::stepSurfaceDayTimeJumpPreset(int deltaSteps) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    const std::size_t nextIndex = stepSurfaceDayTimeJumpPresetIndex(surface_.dayTimeJumpPresetIndex, deltaSteps);
    if (nextIndex != surface_.dayTimeJumpPresetIndex) {
        surface_.dayTimeJumpPresetIndex = nextIndex;
        surface_.surfaceRevision = ++surfaceRevision_;
        prepared_.reset();
    }
    return {};
}

PlanetControl::Result PlanetControl::jumpSurfaceDayTime() {
    if (!surface_.active || surface_.mapOverlayOpen) {
        return std::unexpected("Not in active 3D surface mode.");
    }
    auto status = read();
    if (status.phase == engine::planetRun::Phase::initializing) {
        return std::unexpected("Wait for the planet to finish initializing.");
    }
    if (status.phase == engine::planetRun::Phase::failed) {
        return std::unexpected(status.error.empty() ? "Planet calculation failed." : status.error);
    }
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available.");
    }
    const std::uint64_t initialRunIdentity = status.runIdentity;

    if (isActivePlanetRunPhase(status.phase)) {
        if (status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime) {
            return std::unexpected("Wait for the current Day Time jump to finish.");
        }
        if (status.phase == engine::planetRun::Phase::running) {
            static_cast<void>(pause());
        }
        const auto pauseDeadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(3000);
        do {
            status = read();
            if (status.runIdentity != initialRunIdentity || !isActivePlanetRunPhase(status.phase)) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        } while (std::chrono::steady_clock::now() < pauseDeadline);
        if (status.runIdentity != initialRunIdentity) {
            return std::unexpected("Planet run changed before Day Time jump.");
        }
        if (isActivePlanetRunPhase(status.phase)) {
            return std::unexpected("Could not pause planet calculation before Day Time jump.");
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return std::unexpected(status.error.empty() ? "Planet calculation failed before Day Time jump."
                                                        : status.error);
        }
        if (status.phase != engine::planetRun::Phase::paused || !status.snapshot ||
            status.snapshot->columns() == nullptr) {
            return std::unexpected("No paused planet available for Day Time jump.");
        }
    }

    // Drop stale local elapsed seconds if a Deep-Time step committed before the run paused.
    if (!surface_.relief || surface_.relief->sourceRunIdentity != status.snapshot->runIdentity ||
        surface_.relief->sourceMatterRevision != status.snapshot->revision()) {
        synchronizeSurfaceWithSnapshot(*status.snapshot);
    }

    if (status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
        if (auto entered = enterDayTime(); !entered) {
            return entered;
        }
        const auto modeDeadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(3000);
        do {
            status = read();
            if (status.runIdentity != initialRunIdentity) {
                return std::unexpected("Planet run changed while entering Day Time.");
            }
            if (status.phase == engine::planetRun::Phase::failed) {
                return std::unexpected(status.error.empty() ? "Failed entering Day Time." : status.error);
            }
            if (status.phase == engine::planetRun::Phase::paused && status.snapshot &&
                status.snapshot->columns() != nullptr &&
                status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        } while (std::chrono::steady_clock::now() < modeDeadline);
        if (status.runIdentity != initialRunIdentity || status.phase != engine::planetRun::Phase::paused ||
            !status.snapshot || status.snapshot->columns() == nullptr ||
            status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
            return std::unexpected("Timed out entering Day Time.");
        }
    }

    const double safeLocalElapsedSeconds =
        (std::isfinite(surface_.localElapsedSeconds) && surface_.localElapsedSeconds > 0.0)
            ? surface_.localElapsedSeconds
            : 0.0;
    if (safeLocalElapsedSeconds > 1.0e15) {
        return std::unexpected("Local elapsed surface time exceeds safe Day Time jump range.");
    }
    const auto carriedWholeSeconds = static_cast<std::int64_t>(std::floor(safeLocalElapsedSeconds));
    const double subSecondRemainder =
        std::clamp(safeLocalElapsedSeconds - static_cast<double>(carriedWholeSeconds), 0.0, 0.999999);
    const std::int64_t jumpSeconds = surfaceDayTimeJumpSeconds(surface_.dayTimeJumpPresetIndex);
    const std::int64_t totalWholeAdvanceSeconds = carriedWholeSeconds + jumpSeconds;
    const std::uint64_t previousRevision = status.snapshot->revision();

    if (auto jumped = advanceDayTime(simulation::time::ExactSeconds{totalWholeAdvanceSeconds}, initialRunIdentity,
                                     previousRevision);
        !jumped) {
        return jumped;
    }
    const auto jumpDeadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(12000);
    do {
        status = read();
        if (status.runIdentity != initialRunIdentity) {
            return std::unexpected("Planet run changed while advancing Day Time.");
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return std::unexpected(status.error.empty() ? "Failed advancing Day Time." : status.error);
        }
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot &&
            status.snapshot->columns() != nullptr && status.snapshot->revision() != previousRevision) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    } while (std::chrono::steady_clock::now() < jumpDeadline);
    if (status.runIdentity != initialRunIdentity || status.phase != engine::planetRun::Phase::paused ||
        !status.snapshot || status.snapshot->columns() == nullptr || status.snapshot->revision() == previousRevision) {
        return std::unexpected("Timed out advancing Day Time.");
    }

    // Seed the new flow session, sub-second clock remainder, and cleared seismic displacement BEFORE synchronizing
    // so flow catch-up, bolide timestamps, and seismic forecasts all initialize coherently at {T_after, remainder}.
    cancelAsynchronousSurfaceFlowCatchUp();
    if (!surfaceFlowStore_) {
        surfaceFlowStore_ = std::make_unique<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>();
    }
    static_cast<void>(engine::surfaceFlowPatch::synchronizePersistentSurfaceFlowStoreSession(
        *surfaceFlowStore_, status.snapshot->runIdentity, status.snapshot->revision()));
    surfaceFlowStore_->sessionElapsedSeconds = subSecondRemainder;
    surface_.localElapsedSeconds = subSecondRemainder;
    surface_.seismicCameraDisplacementChartMeters = {0.0, 0.0, 0.0};
    synchronizeSurfaceWithSnapshot(*status.snapshot);
    refreshSurfaceSelection(*status.snapshot);
    surface_.surfaceRevision = ++surfaceRevision_;
    prepared_.reset();
    return {};
}

} // namespace derivean::application
