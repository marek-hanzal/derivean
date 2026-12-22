#include "planet/fn/CoupleSeismicSurfaceFlow.hpp"
#include "planet/service/PlanetControl.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::seismicMechanics;
using namespace engine::surfaceExplorer;

} // namespace

void PlanetControl::synchronizeLiveSeismicState(const engine::planetRun::Snapshot& snapshot) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || snapshot.columns() == nullptr) {
        return;
    }
    if (!liveHazards_.liveSeismicSystem) {
        liveHazards_.liveSeismicSystem = std::make_unique<LiveSeismicSystem>();
    }
    auto& seismicSystem = *liveHazards_.liveSeismicSystem;
    const auto status = read();
    const std::uint64_t planetSeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : status.configuration.seed;
    const std::uint64_t matterRevision = snapshot.revision();
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const auto effectiveTimestamp = computeEffectiveBolideTimestamp(snapshot);
    LiveSeismicStepOutcome settledOutcome{};
    synchronizeLiveSeismicSystem(seismicSystem, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
                                 resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot), effectiveTimestamp,
                                 &settledOutcome);
    if (!settledOutcome.pendingHistoryEvents.empty()) {
        static_cast<void>(commitLiveSeismicHistoryBatch(run_, seismicSystem, settledOutcome));
    }
    if (settledOutcome.seismicLedgerChanged || !settledOutcome.landedIntoLiquidRockfallBoulders.empty()) {
        bool settledTerrainChanged = false;
        LiveSeismicStepOutcome settledFallbackOutcome{};
        applySeismicOutcomeToSurfaceAndFlow(
            surface, &seismicSystem, settledOutcome, radiusMeters, surfaceSession_.surfaceCollision.get(),
            surfaceFlow_.store.get(), surfaceFlow_.workQueue.get(), settledTerrainChanged, &settledFallbackOutcome);
        if (!settledFallbackOutcome.pendingHistoryEvents.empty()) {
            static_cast<void>(commitLiveSeismicHistoryBatch(run_, seismicSystem, settledFallbackOutcome));
        }
    }
    if (surface.relief) {
        const glm::dvec3 observerUnit = surfaceGroundDirection(surface.explorer, radiusMeters);
        const double distanceFromLastCatchUpMeters =
            seismicSystem.hasCaughtUpRegion
                ? (radiusMeters * std::acos(std::clamp(
                                      glm::dot(observerUnit, seismicSystem.lastCatchUpRegionDirectionUnit), -1.0, 1.0)))
                : std::numeric_limits<double>::infinity();
        if (!seismicSystem.hasCaughtUpRegion || distanceFromLastCatchUpMeters > 25'000.0) {
            const auto historyStart =
                engine::surfaceBolides::makeBolideTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds, 0.0);
            const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
            auto catchUpOutcome =
                catchUpLiveSeismicHistoryAtRegion(seismicSystem, historyStart, effectiveTimestamp, &snapshot,
                                                  *surface.relief, observerUnit, atmosphericPressureScale);
            if (commitLiveSeismicHistoryBatch(run_, seismicSystem, catchUpOutcome).has_value()) {
                bool seismicTerrainChanged = false;
                LiveSeismicStepOutcome catchUpFallbackOutcome{};
                applySeismicOutcomeToSurfaceAndFlow(surface, &seismicSystem, catchUpOutcome, radiusMeters,
                                                    surfaceSession_.surfaceCollision.get(), surfaceFlow_.store.get(),
                                                    surfaceFlow_.workQueue.get(), seismicTerrainChanged,
                                                    &catchUpFallbackOutcome);
                if (!catchUpFallbackOutcome.pendingHistoryEvents.empty()) {
                    static_cast<void>(commitLiveSeismicHistoryBatch(run_, seismicSystem, catchUpFallbackOutcome));
                }
            }
        }
        const auto faultForecast = findNearestActiveFaultAndNaturalQuakeForecast(
            &snapshot, surface.relief.get(), planetSeed, radiusMeters, observerUnit, effectiveTimestamp, 3'600.0);
        if (faultForecast.foundActiveFault) {
            surface.nearestActiveFault = faultForecast;
        } else {
            surface.nearestActiveFault.reset();
        }
        if (seismicSystem.seismicLedger) {
            surface.relief = attachLiveSeismicLedger(surface.relief, seismicSystem.seismicLedger);
        }
    }
}

PlanetControl::Result PlanetControl::advanceLiveSeismicStateForStep(const engine::planetRun::Snapshot& snapshot,
                                                                    double deltaSeconds,
                                                                    bool& seismicTerrainChangedOut) {
    seismicTerrainChangedOut = false;
    auto& surface = surfaceSession_.surface;
    if (!surface.active || !surface.relief || !(deltaSeconds > 0.0)) {
        return {};
    }
    if (!liveHazards_.liveSeismicSystem) {
        synchronizeLiveSeismicState(snapshot);
    }
    auto& seismicSystem = *liveHazards_.liveSeismicSystem;
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
    auto outcome = advanceLiveSeismicSystem(seismicSystem, computeEffectiveBolideTimestamp(snapshot), &snapshot,
                                            *surface.relief, surface.explorer, atmosphericPressureScale);
    if (auto committed = commitLiveSeismicHistoryBatch(run_, seismicSystem, outcome); !committed) {
        return std::unexpected(std::move(committed.error()));
    }
    LiveSeismicStepOutcome fallbackOutcome{};
    applySeismicOutcomeToSurfaceAndFlow(surface, &seismicSystem, outcome, radiusMeters,
                                        surfaceSession_.surfaceCollision.get(), surfaceFlow_.store.get(),
                                        surfaceFlow_.workQueue.get(), seismicTerrainChangedOut, &fallbackOutcome);
    if (!fallbackOutcome.pendingHistoryEvents.empty()) {
        if (auto committedFallback = commitLiveSeismicHistoryBatch(run_, seismicSystem, fallbackOutcome);
            !committedFallback) {
            return std::unexpected(std::move(committedFallback.error()));
        }
    }

    const auto& motion = seismicSystem.latestObserverGroundMotion;
    const double altitudeAttenuation =
        surface.explorer.flying ? std::exp(-std::max(surface.explorer.altitudeMeters, 0.0) / 18.0) : 1.0;
    surface.seismicCameraDisplacementChartMeters = motion.displacementChartMeters * altitudeAttenuation;
    if (!surface.explorer.flying && surface.explorer.grounded &&
        motion.peakGroundAccelerationMetersPerSecondSquared > 0.15) {
        const double impulseStepSeconds = std::min(deltaSeconds, 0.05);
        surface.explorer.horizontalVelocityMetersPerSecond +=
            glm::dvec2{motion.accelerationChartMetersPerSecondSquared.x,
                       motion.accelerationChartMetersPerSecondSquared.z} *
            (0.35 * impulseStepSeconds);
        const double verticalLift =
            motion.accelerationChartMetersPerSecondSquared.y - surface.localGravityMetersPerSecondSquared;
        if (verticalLift > 0.0) {
            surface.explorer.radialVelocityMetersPerSecond += verticalLift * impulseStepSeconds;
        }
        seismicTerrainChangedOut = true;
    }
    refreshSurfaceDynamicBolidePresentation(snapshot);
    return {};
}

} // namespace derivean::application
