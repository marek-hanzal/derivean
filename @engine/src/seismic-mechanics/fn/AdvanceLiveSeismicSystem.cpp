#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/InternalLiveSeismicHelpers.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <memory>

namespace derivean::engine::seismicMechanics {

LiveSeismicStepOutcome advanceLiveSeismicSystem(LiveSeismicSystem& system,
                                                const liveSurfaceTime::ExactLiveSurfaceTimestamp& targetTimestamp,
                                                const planetRun::Snapshot* snapshot,
                                                const surfaceExplorer::SurfaceRelief& relief,
                                                const surfaceExplorer::SurfaceExplorer& explorer,
                                                double atmosphericPressureScale,
                                                simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    const double deltaSeconds =
        liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(deltaSeconds > 0.0)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const liveSurfaceTime::ExactLiveSurfaceTimestamp previousTimestamp = system.currentTimestamp;
    const std::int64_t previousThermalBucket =
        liveSurfaceTime::computeLiveSurfaceThermalBucketIndex(previousTimestamp, fissureThermalCoolingBucketSeconds);
    const bool wasWarmBefore = anyLiveSeismicFissureVisiblyIncandescent(system.seismicLedger.get(), previousTimestamp);
    const glm::dvec3 observerDirection = surfaceExplorer::surfaceGroundDirection(explorer, system.planetRadiusMeters);

    const auto generatedEvents =
        generateTectonicSeismicEventsInInterval(system.planetSeed, previousTimestamp, targetTimestamp, snapshot,
                                                &relief, observerDirection, system.planetRadiusMeters);
    if (generatedEvents.empty() && system.activeWaves.empty() && system.rockfallBoulders.empty() &&
        system.activePlumes.empty()) {
        system.currentTimestamp = targetTimestamp;
        system.latestObserverGroundMotion = {};
        const std::int64_t nextThermalBucket = liveSurfaceTime::computeLiveSurfaceThermalBucketIndex(
            system.currentTimestamp, fissureThermalCoolingBucketSeconds);
        const LiveSeismicLedger* activeLedger = system.seismicLedger.get();
        const bool isWarmNow = anyLiveSeismicFissureVisiblyIncandescent(activeLedger, system.currentTimestamp);
        const bool cooledBelow = wasWarmBefore && !isWarmNow;
        if (isWarmNow || cooledBelow) {
            std::shared_ptr<LiveSeismicLedger> mutableLedger;
            auto& ledger = detail::ensureMutableSeismicLedger(system, mutableLedger);
            ledger.currentTimestamp = system.currentTimestamp;
            if ((isWarmNow && nextThermalBucket > previousThermalBucket) || cooledBelow) {
                ++ledger.thermalBucketRevision;
                outcome.thermalCoolingBucketChanged = true;
            }
            system.seismicLedger = std::move(mutableLedger);
            if (outcome.thermalCoolingBucketChanged) {
                ++system.visualRevision;
            }
        }
        return outcome;
    }

    detail::SeismicStepRollbackSnapshot rollbackSnapshot = detail::captureSeismicStepRollbackSnapshot(system);
    detail::SeismicHistoryBatchContext batchContext{};

    for (SeismicWaveEvent wave : generatedEvents) {
        if (batchContext.failed) {
            break;
        }
        if (!detail::hasProcessedTectonicSeismicEvent(system, wave.eventIdentifier)) {
            detail::recordProcessedTectonicSeismicEvent(system, wave.eventIdentifier, rollbackSnapshot, batchContext);
            if (batchContext.failed) {
                break;
            }
            const std::size_t waveBatchIndex =
                detail::ensureEarthquakeHistoryEventQueued(system, wave, outcome, batchContext);
            registerSeismicWaveEvent(system, wave);
            const std::size_t newlyActivatedIndex = outcome.newlyActivatedWaves.size();
            outcome.newlyActivatedWaves.push_back(wave);
            detail::bindNewlyActivatedWaveToBatch(outcome, newlyActivatedIndex, waveBatchIndex);
        }
    }

    system.currentTimestamp = targetTimestamp;

    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    for (auto& wave : system.activeWaves) {
        if (batchContext.failed) {
            break;
        }
        detail::evaluateCausalNearFieldFailuresForWave(system, wave, previousTimestamp, targetTimestamp, snapshot,
                                                       relief, atmosphericPressureScale, mutableLedger, outcome,
                                                       batchContext);
    }

    std::erase_if(system.activeWaves, [&](const SeismicWaveEvent& wave) noexcept {
        return liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(system.currentTimestamp, wave.originTimestamp) >
               wave.maximumPropagationLifetimeSeconds;
    });

    system.latestObserverGroundMotion = evaluateSuperposedSeismicGroundMotion(
        system.activeWaves, system.currentTimestamp, explorer, system.planetRadiusMeters);

    detail::advanceRockfallBouldersAndPlumes(system, system.currentTimestamp, &relief, mutableLedger, outcome,
                                             batchContext);

    if (outcome.seismicLedgerChanged) {
        auto& ledger = detail::ensureMutableSeismicLedger(system, mutableLedger);
        ++ledger.ledgerRevision;
        ledger.currentTimestamp = system.currentTimestamp;
    }

    const std::int64_t nextThermalBucket = liveSurfaceTime::computeLiveSurfaceThermalBucketIndex(
        system.currentTimestamp, fissureThermalCoolingBucketSeconds);
    const LiveSeismicLedger* activeLedger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    const bool isWarmNow = anyLiveSeismicFissureVisiblyIncandescent(activeLedger, system.currentTimestamp);
    const bool cooledBelow = wasWarmBefore && !isWarmNow;
    const bool shouldPublishLedger = mutableLedger || isWarmNow || cooledBelow;
    if (shouldPublishLedger) {
        auto& ledger = detail::ensureMutableSeismicLedger(system, mutableLedger);
        ledger.currentTimestamp = system.currentTimestamp;
        if ((isWarmNow && nextThermalBucket > previousThermalBucket) || cooledBelow) {
            ++ledger.thermalBucketRevision;
            outcome.thermalCoolingBucketChanged = true;
        }
    }

    const bool shouldIncrementVisualRevision = !system.activeWaves.empty() || !system.rockfallBoulders.empty() ||
                                               !system.activePlumes.empty() || outcome.seismicLedgerChanged ||
                                               outcome.thermalCoolingBucketChanged;
    static_cast<void>(detail::finalizeDirectHistoryLedgerCommit(system, outcome, rollbackSnapshot, batchContext,
                                                                effectiveHistoryLedger, mutableLedger,
                                                                shouldPublishLedger, shouldIncrementVisualRevision));
    return outcome;
}

} // namespace derivean::engine::seismicMechanics
