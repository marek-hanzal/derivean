#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <thread>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;

} // namespace

void PlanetControl::refreshLocalSurfaceFlowPatch(const engine::planetRun::Snapshot& snapshot, bool forceReinitialize) {
    if (!surface_.active || !surface_.relief) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 currentDirection = surfaceExplorerDirection(surface_.explorer, radiusMeters);
    const std::uint64_t matterRevision = snapshot.sample->matter->fields->revision;
    if (!surfaceFlowStore_) {
        surfaceFlowStore_ = std::make_unique<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>();
    }
    const bool sessionReset = engine::surfaceFlowPatch::synchronizePersistentSurfaceFlowStoreSession(
        *surfaceFlowStore_, snapshot.runIdentity, matterRevision);
    if (sessionReset) {
        surface_.localElapsedSeconds = 0.0;
    }
    const bool needsSwitch = forceReinitialize || sessionReset ||
                             engine::surfaceFlowPatch::shouldSwitchPersistentSurfaceFlowTile(
                                 *surfaceFlowStore_, currentDirection, radiusMeters, forceReinitialize);
    if (!needsSwitch) {
        if (const auto* activePatch = engine::surfaceFlowPatch::activePersistentSurfaceFlowTile(*surfaceFlowStore_)) {
            surface_.hasActiveSurfaceFlow = activePatch->hasActiveMobileFlow;
            surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, activePatch->snapshot);
        }
        return;
    }
    if (!surfaceFlowWorkQueue_) {
        const std::size_t threads = std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 4U);
        surfaceFlowWorkQueue_ = std::make_unique<core::WorkQueue>(threads);
    }
    auto selected = engine::surfaceFlowPatch::selectOrAcquirePersistentSurfaceFlowTile(
        *surfaceFlowStore_, snapshot, currentDirection, surface_.localElapsedSeconds, forceReinitialize,
        surfaceFlowWorkQueue_.get());
    if (!selected) {
        surface_.hasActiveSurfaceFlow = false;
        surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, nullptr);
        return;
    }
    surface_.localElapsedSeconds = surfaceFlowStore_->sessionElapsedSeconds;
    surface_.hasActiveSurfaceFlow = (*selected)->hasActiveMobileFlow;
    surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, (*selected)->snapshot);
}

PlanetControl::Result PlanetControl::setSurfaceLiveTimePlaying(bool playing) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (surface_.liveTimePlaying != playing) {
        surface_.liveTimePlaying = playing;
        ++surfaceRevision_;
        surface_.surfaceRevision = surfaceRevision_;
        prepared_.reset();
    }
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceLiveTime() {
    return setSurfaceLiveTimePlaying(!surface_.liveTimePlaying);
}

PlanetControl::Result PlanetControl::stepSurfaceLiveTime(double deltaSeconds) {
    if (!surface_.active || surface_.mapOverlayOpen) {
        return std::unexpected("Not in active 3D surface mode.");
    }
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return std::unexpected("Live surface step duration must be finite and positive.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto& snapshot = *status.snapshot;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    synchronizeSurfaceWithSnapshot(snapshot);

    const auto startClock = simulation::time::advanceSimulationClock(
        snapshot.sample->time.elapsedSeconds.toSimulationClock(), surface_.localElapsedSeconds);

    lastSurfaceFlowMilliseconds_ = 0.0;
    lastSurfaceCollisionMilliseconds_ = 0.0;
    const bool motionSteppedAlready = std::exchange(surfaceMotionSteppedSinceLiveStep_, false);
    bool needsStationaryAdvance = false;
    if (surfaceFlowStore_) {
        if (!surfaceFlowWorkQueue_) {
            const std::size_t threads = std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 4U);
            surfaceFlowWorkQueue_ = std::make_unique<core::WorkQueue>(threads);
        }
        const auto flowStart = std::chrono::steady_clock::now();
        auto stepped = engine::surfaceFlowPatch::stepActivePersistentSurfaceFlowTile(
            *surfaceFlowStore_, startClock, deltaSeconds, surfaceFlowWorkQueue_.get());
        lastSurfaceFlowMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flowStart).count();
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        surface_.localElapsedSeconds = surfaceFlowStore_->sessionElapsedSeconds;
        const auto* activePatch = engine::surfaceFlowPatch::activePersistentSurfaceFlowTile(*surfaceFlowStore_);
        if (activePatch != nullptr && activePatch->hasActiveMobileFlow) {
            const auto previousRelief = surface_.relief;
            surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, activePatch->snapshot);
            surface_.hasActiveSurfaceFlow = true;
            if (!surface_.explorer.flying && previousRelief && surface_.relief) {
                reconcileSurfaceSupport(surface_.explorer, radiusMeters, *previousRelief, *surface_.relief);
                needsStationaryAdvance = true;
            }
        }
    } else {
        surface_.localElapsedSeconds += deltaSeconds;
    }

    if (!motionSteppedAlready && !surface_.explorer.flying &&
        (needsStationaryAdvance || hasActiveSurfaceExplorerTransition(surface_.explorer))) {
        if (!surfaceCollision_) {
            surfaceCollision_ = std::make_unique<SurfacePlayerCollision>();
        }
        const auto collisionStart = std::chrono::steady_clock::now();
        SurfaceMotion stationary{};
        advanceSurfaceExplorer(*surfaceCollision_, surface_.explorer, stationary, radiusMeters,
                               surface_.localGravityMetersPerSecondSquared, maximumSurfaceAltitudeMeters,
                               std::min(deltaSeconds, 0.05), surface_.relief.get());
        lastSurfaceCollisionMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - collisionStart).count();
    }

    surface_.groundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(surface_.explorer, radiusMeters, surface_.relief.get());
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

} // namespace derivean::application
