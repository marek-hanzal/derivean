#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"

#include "history/service/CausalHistoryLedger.hpp"
#include "live-surface-time/constant/LiveSurfaceTimeConstants.hpp"
#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>

namespace derivean::engine::seismicMechanics {
namespace {

void settleAirborneRockfallBouldersIntoLedger(LiveSeismicSystem& system,
                                              const liveSurfaceTime::ExactLiveSurfaceTimestamp& safeTimestamp,
                                              LiveSeismicStepOutcome* settledOutcomeOut) {
    if (!system.seismicLedger && system.rockfallBoulders.empty()) {
        return;
    }
    std::shared_ptr<LiveSeismicLedger> updated;
    const auto ensureUpdatedLedger = [&]() -> LiveSeismicLedger& {
        if (!updated) {
            updated = system.seismicLedger ? std::make_shared<LiveSeismicLedger>(*system.seismicLedger)
                                           : std::make_shared<LiveSeismicLedger>();
        }
        return *updated;
    };
    LiveSeismicStepOutcome localOutcome{};
    LiveSeismicStepOutcome& targetOutcome = settledOutcomeOut != nullptr ? *settledOutcomeOut : localOutcome;
    bool settledAnyBoulder = false;
    std::uint32_t depositionSequence = 0U;
    for (const auto& boulder : system.rockfallBoulders) {
        if (boulder.settled) {
            continue;
        }
        if (boulder.pendingLiquidAbsorption && settledOutcomeOut != nullptr) {
            targetOutcome.landedIntoLiquidRockfallBoulders.push_back(buildLandedLiquidRockfallBoulderPacket(boulder));
            continue;
        }
        auto committedBoulder = commitLandedRockfallBoulderIntoLedgerWithBatch(
            ensureUpdatedLedger(), boulder, system.planetRadiusMeters, &targetOutcome.pendingHistoryEvents,
            system.sourceRunIdentity, ++depositionSequence);
        if (!committedBoulder) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(committedBoulder.error());
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            return;
        }
        if (committedBoulder->emittedHistoryEvent) {
            targetOutcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
                .targetKind = LiveSeismicHistoryBindingTargetKind::DepositedTalusPatch,
                .batchEntryIndex = committedBoulder->historyBatchIndex,
                .causeBatchEntryIndex = boulder.pendingLocalCauseBatchIndex,
                .targetIndex = committedBoulder->patchIndex,
            });
        }
        settledAnyBoulder = true;
    }
    if (system.historyLedger != nullptr && !targetOutcome.pendingHistoryEvents.empty()) {
        auto committed =
            system.historyLedger->recordEventBatch(targetOutcome.pendingHistoryEvents, system.sourceRunIdentity);
        if (!committed) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(committed.error());
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            return;
        }
        targetOutcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        auto& ledger = ensureUpdatedLedger();
        if (settledAnyBoulder) {
            ++ledger.ledgerRevision;
            targetOutcome.seismicLedgerChanged = true;
        }
        ledger.currentTimestamp = safeTimestamp;
        system.seismicLedger = std::move(updated);
        bindCommittedLiveSeismicHistoryIdentifiers(system, targetOutcome, *committed);
        targetOutcome.pendingHistoryEvents.clear();
        targetOutcome.pendingHistoryBindings.clear();
        return;
    }
    if (system.seismicLedger || settledAnyBoulder) {
        auto& ledger = ensureUpdatedLedger();
        if (settledAnyBoulder) {
            ++ledger.ledgerRevision;
            targetOutcome.seismicLedgerChanged = true;
        }
        ledger.currentTimestamp = safeTimestamp;
        system.seismicLedger = std::move(updated);
    }
}

} // namespace

void synchronizeLiveSeismicSystem(LiveSeismicSystem& system, std::uint64_t runIdentity, std::uint64_t matterRevision,
                                  std::uint64_t planetSeed, double planetRadiusMeters,
                                  double surfaceGravityMetersPerSecondSquared,
                                  const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp,
                                  LiveSeismicStepOutcome* settledOutcomeOut, simulation::time::TimeMode currentTimeMode,
                                  bool allowTransientAirborneSettlement) {
    const liveSurfaceTime::ExactLiveSurfaceTimestamp safeTimestamp =
        currentTimestamp.wholeSeconds < 0 ? liveSurfaceTime::ExactLiveSurfaceTimestamp{0, 0.0} : currentTimestamp;
    const bool sameRun = system.initialized && system.sourceRunIdentity == runIdentity;
    const bool matterRevisionChanged = !system.initialized || system.sourceMatterRevision != matterRevision;
    const double deltaSeconds =
        system.initialized
            ? liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(safeTimestamp, system.currentTimestamp)
            : 0.0;
    const bool geologicalEpochJump = liveSurfaceTime::isGeologicalEpochJump(
        sameRun, system.initialized, system.currentTimestamp, safeTimestamp, currentTimeMode, matterRevisionChanged);
    const bool transientClockJumped = sameRun && !geologicalEpochJump &&
                                      deltaSeconds > liveSurfaceTime::liveSurfaceTransientClockJumpThresholdSeconds;

    system.planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    system.surfaceGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);

    if (!sameRun || geologicalEpochJump) {
        system.sourceRunIdentity = runIdentity;
        system.sourceMatterRevision = matterRevision;
        system.planetSeed = planetSeed;
        system.currentTimestamp = safeTimestamp;
        system.lastTimeMode = currentTimeMode;
        system.activeWaves.clear();
        system.activePlumes.clear();
        system.latestObserverGroundMotion = {};
        system.subsurfaceMeltDonors.clear();
        system.rockfallBoulders.clear();
        system.processedTectonicEventIdentifiers.clear();
        system.processedTectonicEventIdentifierIndex.clear();
        system.caughtUpRegionRecords.clear();
        system.seismicLedger.reset();
        system.latestStrongestMagnitude = 0.0;
        system.hasCaughtUpRegion = false;
        system.initialized = true;
        ++system.visualRevision;
        return;
    }

    system.sourceMatterRevision = matterRevision;
    system.planetSeed = planetSeed;
    system.lastTimeMode = currentTimeMode;

    if (transientClockJumped) {
        if (!allowTransientAirborneSettlement && !system.rockfallBoulders.empty()) {
            // Defer transient rockfall settlement while a planetary boundary candidate blocks mandatory history
            // commits so airborne boulders settle cleanly with full liquid handoff and causal history once idle.
            ++system.visualRevision;
            return;
        }
        system.currentTimestamp = safeTimestamp;
        system.activeWaves.clear();
        settleAirborneRockfallBouldersIntoLedger(system, safeTimestamp, settledOutcomeOut);
        if (settledOutcomeOut == nullptr || !settledOutcomeOut->mandatoryWriteFailed) {
            system.rockfallBoulders.clear();
        }
        system.activePlumes.clear();
        system.latestObserverGroundMotion = {};
        ++system.visualRevision;
        return;
    }

    if (matterRevisionChanged) {
        // Small Day-Time revision advance: preserve active waves, airborne rockfall boulders, plumes, fissures, and
        // melt donor ledgers continuously across the Day-Time boundary.
        if (deltaSeconds > 0.0) {
            system.currentTimestamp = safeTimestamp;
            if (system.seismicLedger) {
                auto updatedLedger = std::make_shared<LiveSeismicLedger>(*system.seismicLedger);
                updatedLedger->currentTimestamp = system.currentTimestamp;
                system.seismicLedger = std::move(updatedLedger);
            }
        }
        ++system.visualRevision;
    }
}

void registerSeismicWaveEvent(LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent) {
    if (system.activeWaves.size() >= maximumActiveSeismicWaves) {
        system.activeWaves.erase(system.activeWaves.begin());
    }
    system.activeWaves.push_back(waveEvent);
    system.latestStrongestMagnitude = std::max(system.latestStrongestMagnitude, waveEvent.momentMagnitude);
    ++system.visualRevision;
}

void registerVolumetricPlumeTrack(LiveSeismicSystem& system, std::uint64_t eventIdentifier,
                                  const liveSurfaceTime::ExactLiveSurfaceTimestamp& spawnTimestamp,
                                  const VolumetricPlumeInstance& instance) {
    if (!(instance.totalLifetimeSeconds > 0.0f) || !(instance.dustDensityScale > 0.0f)) {
        return;
    }
    if (system.activePlumes.size() >= maximumActiveVolumetricPlumes) {
        system.activePlumes.erase(system.activePlumes.begin());
    }
    ActiveVolumetricPlumeTrack track{
        .eventIdentifier = eventIdentifier,
        .spawnTimestamp = spawnTimestamp,
        .instance = instance,
    };
    track.instance.elapsedAgeSeconds = static_cast<float>(
        std::max(0.0, liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(system.currentTimestamp, spawnTimestamp)));
    system.activePlumes.push_back(track);
    ++system.visualRevision;
}

void appendRockfallDynamicVoxelInstances(const LiveSeismicSystem& system,
                                         std::vector<ballisticVoxels::DynamicSurfaceVoxelInstance>& instancesOut) {
    instancesOut.reserve(instancesOut.size() + system.rockfallBoulders.size());
    for (const auto& boulder : system.rockfallBoulders) {
        if (boulder.settled) {
            continue;
        }
        instancesOut.push_back(ballisticVoxels::DynamicSurfaceVoxelInstance{
            .worldPositionMeters = boulder.worldPositionMeters,
            .worldOrientation = boulder.voxelGridOrientation,
            .voxelEdgeMeters = boulder.voxelEdgeMeters,
            .matteAlbedoRgb = boulder.matteAlbedoRgb,
            .temperatureKelvin = boulder.temperatureKelvin,
            .materialSeed = boulder.materialSeed,
        });
    }
}

void collectActiveVolumetricPlumeInstances(const LiveSeismicSystem& system,
                                           std::vector<VolumetricPlumeInstance>& plumesOut) {
    plumesOut.clear();
    plumesOut.reserve(system.activePlumes.size());
    for (const auto& track : system.activePlumes) {
        if (track.instance.elapsedAgeSeconds < track.instance.totalLifetimeSeconds) {
            plumesOut.push_back(track.instance);
        }
    }
}

} // namespace derivean::engine::seismicMechanics
