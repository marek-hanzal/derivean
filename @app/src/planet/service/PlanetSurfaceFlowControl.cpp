#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <thread>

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
    const bool needsReinitialize =
        forceReinitialize || !surfaceFlowPatch_ || surfaceFlowPatch_->sourceRunIdentity != snapshot.runIdentity ||
        surfaceFlowPatch_->sourceMatterRevision != matterRevision ||
        engine::surfaceFlowPatch::shouldRecenterLocalSurfaceFlowPatch(*surfaceFlowPatch_, currentDirection);
    if (!needsReinitialize) {
        return;
    }
    if (!surfaceFlowPatch_) {
        surfaceFlowPatch_ = std::make_unique<engine::surfaceFlowPatch::LocalSurfaceFlowPatch>();
    }
    const auto liveClock = simulation::time::advanceSimulationClock(
        snapshot.sample->time.elapsedSeconds.toSimulationClock(), surface_.localElapsedSeconds);
    engine::surfaceFlowPatch::initializeLocalSurfaceFlowPatch(*surfaceFlowPatch_, snapshot, *surface_.relief,
                                                              currentDirection, liveClock);
    surface_.hasActiveSurfaceFlow = surfaceFlowPatch_->hasActiveMobileFlow;
    surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, surfaceFlowPatch_->snapshot);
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
    surface_.localElapsedSeconds += deltaSeconds;

    lastSurfaceFlowMilliseconds_ = 0.0;
    lastSurfaceCollisionMilliseconds_ = 0.0;
    if (surfaceFlowPatch_ && surfaceFlowPatch_->hasActiveMobileFlow) {
        if (!surfaceFlowWorkQueue_) {
            const std::size_t threads = std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 4U);
            surfaceFlowWorkQueue_ = std::make_unique<core::WorkQueue>(threads);
        }
        const auto flowStart = std::chrono::steady_clock::now();
        auto stepped = engine::surfaceFlowPatch::stepLocalSurfaceFlowPatch(*surfaceFlowPatch_, startClock, deltaSeconds,
                                                                           surfaceFlowWorkQueue_.get());
        lastSurfaceFlowMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flowStart).count();
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        const auto previousRelief = surface_.relief;
        surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, surfaceFlowPatch_->snapshot);
        surface_.hasActiveSurfaceFlow = surfaceFlowPatch_->hasActiveMobileFlow;
        if (!surface_.explorer.flying && previousRelief && surface_.relief) {
            reconcileSurfaceSupport(surface_.explorer, radiusMeters, *previousRelief, *surface_.relief);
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
    }

    surface_.groundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(surface_.explorer, radiusMeters, surface_.relief.get());
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

} // namespace derivean::application
