#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"
#include "surface-session/fn/StepLiveSurfaceHazards.hpp"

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
using namespace engine::surfaceSession;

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
    const simulation::time::TimeMode currentTimeMode =
        snapshot.sample ? snapshot.sample->time.mode : simulation::time::TimeMode::DayTime;
    const auto liveCommitGuard = run_.tryAcquireLiveHistoryCommitGuard();
    const bool allowTransientSettlement = static_cast<bool>(liveCommitGuard);
    const auto couplingTarget = makeSurfaceCouplingTarget(surfaceSession_, surfaceFlow_);

    const auto previousSeismicLedger = seismicSystem.seismicLedger;
    const auto previousRockfallBoulders = seismicSystem.rockfallBoulders;
    const auto previousTimestamp = seismicSystem.currentTimestamp;
    LiveSeismicStepOutcome settledOutcome{};
    synchronizeLiveSeismicSystem(seismicSystem, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
                                 resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot), effectiveTimestamp,
                                 allowTransientSettlement ? &settledOutcome : nullptr, currentTimeMode,
                                 allowTransientSettlement);
    bool settledCommitSucceeded = true;
    if (allowTransientSettlement && !settledOutcome.pendingHistoryEvents.empty()) {
        if (const auto commitResult = commitLiveSeismicHistoryBatch(run_, seismicSystem, settledOutcome);
            !commitResult) {
            seismicSystem.seismicLedger = previousSeismicLedger;
            seismicSystem.rockfallBoulders = previousRockfallBoulders;
            seismicSystem.currentTimestamp = previousTimestamp;
            settledCommitSucceeded = false;
        }
    }
    if (allowTransientSettlement && settledCommitSucceeded &&
        (settledOutcome.seismicLedgerChanged || !settledOutcome.landedIntoLiquidRockfallBoulders.empty())) {
        const auto preFallbackSeismicLedger = seismicSystem.seismicLedger;
        bool settledTerrainChanged = false;
        LiveSeismicStepOutcome settledFallbackOutcome{};
        applySeismicOutcomeToSurfaceAndFlow(couplingTarget, &snapshot, &seismicSystem, settledOutcome, radiusMeters,
                                            settledTerrainChanged, &settledFallbackOutcome);
        if (!settledFallbackOutcome.pendingHistoryEvents.empty()) {
            if (const auto fallbackCommit = commitLiveSeismicHistoryBatch(run_, seismicSystem, settledFallbackOutcome);
                !fallbackCommit) {
                seismicSystem.seismicLedger = preFallbackSeismicLedger;
            }
        }
    }
    if (surface.relief) {
        const glm::dvec3 observerUnit = surfaceGroundDirection(surface.explorer, radiusMeters);
        const double distanceFromLastCatchUpMeters =
            seismicSystem.hasCaughtUpRegion
                ? (radiusMeters * std::acos(std::clamp(
                                      glm::dot(observerUnit, seismicSystem.lastCatchUpRegionDirectionUnit), -1.0, 1.0)))
                : std::numeric_limits<double>::infinity();
        if (allowTransientSettlement &&
            (!seismicSystem.hasCaughtUpRegion || distanceFromLastCatchUpMeters > 25'000.0)) {
            const auto preCatchUpLedger = seismicSystem.seismicLedger;
            const auto historyStart =
                engine::surfaceBolides::makeBolideTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds, 0.0);
            const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
            auto catchUpOutcome =
                catchUpLiveSeismicHistoryAtRegion(seismicSystem, historyStart, effectiveTimestamp, &snapshot,
                                                  *surface.relief, observerUnit, atmosphericPressureScale);
            if (commitLiveSeismicHistoryBatch(run_, seismicSystem, catchUpOutcome).has_value()) {
                const auto preCatchUpFallbackLedger = seismicSystem.seismicLedger;
                bool seismicTerrainChanged = false;
                LiveSeismicStepOutcome catchUpFallbackOutcome{};
                applySeismicOutcomeToSurfaceAndFlow(couplingTarget, &snapshot, &seismicSystem, catchUpOutcome,
                                                    radiusMeters, seismicTerrainChanged, &catchUpFallbackOutcome);
                if (!catchUpFallbackOutcome.pendingHistoryEvents.empty()) {
                    if (const auto fallbackCommit =
                            commitLiveSeismicHistoryBatch(run_, seismicSystem, catchUpFallbackOutcome);
                        !fallbackCommit) {
                        seismicSystem.seismicLedger = preCatchUpFallbackLedger;
                    }
                }
            } else {
                seismicSystem.seismicLedger = preCatchUpLedger;
                seismicSystem.hasCaughtUpRegion = false;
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
                                                                    double playerImpulseDeltaSeconds,
                                                                    bool& seismicTerrainChangedOut) {
    seismicTerrainChangedOut = false;
    auto& surface = surfaceSession_.surface;
    if (!surface.active || !surface.relief || !(deltaSeconds > 0.0)) {
        return {};
    }
    if (!liveHazards_.liveSeismicSystem) {
        synchronizeLiveSeismicState(snapshot);
    }
    const auto couplingTarget = makeSurfaceCouplingTarget(surfaceSession_, surfaceFlow_);
    auto stepped = advanceGuardedLiveSeismicStep(
        run_, *liveHazards_.liveSeismicSystem, snapshot, computeEffectiveBolideTimestamp(snapshot), couplingTarget,
        deltaSeconds, surface.localGravityMetersPerSecondSquared, surface.seismicCameraDisplacementChartMeters,
        playerImpulseDeltaSeconds);
    if (!stepped) {
        return std::unexpected(std::move(stepped.error()));
    }
    seismicTerrainChangedOut = stepped->seismicTerrainChanged;
    refreshSurfaceDynamicBolidePresentation(snapshot);
    return {};
}

} // namespace derivean::application
