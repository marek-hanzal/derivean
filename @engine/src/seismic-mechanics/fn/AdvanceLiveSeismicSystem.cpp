// Cohesive live seismic system stepper (546 lines): advances world-fixed seismic waves, batched full-history
// regional permanent-scar catch-up, strictly causal near-field fissures & Newmark rockfalls, donor melt, and plumes.
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"

#include "history/service/CausalHistoryLedger.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::seismicMechanics {
namespace {

[[nodiscard]] std::int64_t computeFissureThermalBucket(const surfaceBolides::ExactBolideTimestamp& timestamp) noexcept {
    return static_cast<std::int64_t>(
        std::floor(timestamp.approximateTotalSeconds() / fissureThermalCoolingBucketSeconds));
}

[[nodiscard]] LiveSeismicLedger& ensureMutableSeismicLedger(LiveSeismicSystem& system,
                                                            std::shared_ptr<LiveSeismicLedger>& mutableLedger) {
    if (!mutableLedger) {
        mutableLedger = system.seismicLedger ? std::make_shared<LiveSeismicLedger>(*system.seismicLedger)
                                             : std::make_shared<LiveSeismicLedger>();
    }
    return *mutableLedger;
}

[[nodiscard]] bool ledgerContainsFissureIdentifier(const LiveSeismicSystem& system,
                                                   const std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                                   std::uint64_t eventIdentifier) noexcept {
    const LiveSeismicLedger* ledger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    if (ledger == nullptr) {
        return false;
    }
    return std::ranges::any_of(ledger->fissures,
                               [eventIdentifier](const PersistentSeismicFissureEdit& fissure) noexcept {
                                   return fissure.eventIdentifier == eventIdentifier;
                               });
}

[[nodiscard]] bool ledgerContainsRockfallCarveIdentifier(const LiveSeismicSystem& system,
                                                         const std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                                         std::uint64_t eventIdentifier) noexcept {
    const LiveSeismicLedger* ledger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    if (ledger == nullptr) {
        return false;
    }
    return std::ranges::any_of(ledger->rockfallCarves,
                               [eventIdentifier](const PersistentRockfallCarveEdit& carve) noexcept {
                                   return carve.eventIdentifier == eventIdentifier;
                               });
}

[[nodiscard]] bool hasProcessedTectonicSeismicEvent(const LiveSeismicSystem& system,
                                                    std::uint64_t eventIdentifier) noexcept {
    return system.processedTectonicEventIdentifierIndex.contains(eventIdentifier);
}

void recordProcessedTectonicSeismicEvent(LiveSeismicSystem& system, std::uint64_t eventIdentifier) {
    if (system.processedTectonicEventIdentifierIndex.insert(eventIdentifier).second) {
        static_cast<void>(system.processedTectonicEventIdentifiers.append(eventIdentifier));
    }
}

void ensureEarthquakeHistoryEventRecorded(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                          simulation::history::CausalHistoryLedger* historyLedger) {
    if (historyLedger == nullptr || wave.historyEventIdentifier != simulation::history::invalidHistoryEventIdentifier) {
        return;
    }
    const simulation::history::HistoryEventRecord earthquakeEvent{
        .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
        .eventKind = simulation::history::HistoryEventKind::EarthquakeRupture,
        .position =
            simulation::history::HistoryPosition{
                .runIdentifier = system.sourceRunIdentity,
                .exactTimeSeconds = simulation::time::ExactSeconds{wave.originTimestamp.wholeSeconds},
                .clockModeIdentifier = 1U,
            },
        .carrier =
            simulation::history::CarrierReference{
                .carrierKind = simulation::history::CarrierKind::FaultSegment,
                .localIndex = wave.sourceSurfaceCellIndex,
            },
        .primaryQuantity = wave.momentMagnitude,
        .secondaryQuantity = wave.seismicMomentNewtonMeters,
    };
    if (const auto recorded = historyLedger->recordEvent(earthquakeEvent); recorded) {
        wave.historyEventIdentifier = *recorded;
    }
}

void commitNearFieldBrittleFissureForWave(
    LiveSeismicSystem& system, SeismicWaveEvent& wave, const surfaceBolides::ExactBolideTimestamp& ruptureTimestamp,
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief& relief,
    const glm::dvec3& targetDirectionUnit, const LocalCrustalElasticProperties& elasticProperties,
    double atmosphericPressureScale, std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome,
    simulation::history::CausalHistoryLedger* historyLedger) {
    if (ledgerContainsFissureIdentifier(system, mutableLedger, wave.eventIdentifier)) {
        return;
    }
    ensureEarthquakeHistoryEventRecorded(system, wave, historyLedger);
    const AuthoritativeMeltAvailabilitySample melt =
        sampleAuthoritativeShallowMeltAvailability(snapshot, &relief, targetDirectionUnit);
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, targetDirectionUnit, hint);
    const double groundElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
    const glm::dvec3 groundWorld = targetDirectionUnit * (system.planetRadiusMeters + groundElevationMeters);
    const double fissureFloorAreaSquareMeters = computeBrittleFissureFloorAreaSquareMeters(wave.momentMagnitude);
    const ConservedFissureMeltTransaction meltTransaction =
        withdrawSubsurfaceMeltFromDonorLedger(system.subsurfaceMeltDonors, melt, fissureFloorAreaSquareMeters);
    PersistentSeismicFissureEdit fissure = buildBrittleSeismicFissureEdit(
        wave.eventIdentifier, ruptureTimestamp, targetDirectionUnit, wave.strikeAxisUnit, system.planetRadiusMeters,
        wave.momentMagnitude, elasticProperties, melt, &meltTransaction);
    fissure.causeEventIdentifier = wave.historyEventIdentifier;
    auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
    if (historyLedger != nullptr) {
        const simulation::history::HistoryEventRecord fissureEvent{
            .causeEventIdentifier = wave.historyEventIdentifier,
            .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
            .eventKind = simulation::history::HistoryEventKind::FissureFormation,
            .position =
                simulation::history::HistoryPosition{
                    .runIdentifier = system.sourceRunIdentity,
                    .exactTimeSeconds = simulation::time::ExactSeconds{ruptureTimestamp.wholeSeconds},
                    .clockModeIdentifier = 1U,
                },
            .carrier =
                simulation::history::CarrierReference{
                    .carrierKind = simulation::history::CarrierKind::FaultSegment,
                    .localIndex = wave.sourceSurfaceCellIndex,
                },
            .primaryQuantity = fissure.halfLengthMeters,
            .secondaryQuantity = meltTransaction.withdrawnVolumeCubicMeters,
            .payloadChannelIndex = ledger.fissures.size(),
        };
        if (const auto recordedFissure = historyLedger->recordEvent(fissureEvent); recordedFissure) {
            fissure.historyEventIdentifier = *recordedFissure;
            if (fissure.hasEmergentMelt && meltTransaction.authorized) {
                const simulation::history::HistoryEventRecord splashEvent{
                    .causeEventIdentifier = fissure.historyEventIdentifier,
                    .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
                    .eventKind = simulation::history::HistoryEventKind::SurfaceFlowSplash,
                    .position = fissureEvent.position,
                    .carrier = fissureEvent.carrier,
                    .primaryQuantity = meltTransaction.withdrawnVolumeCubicMeters,
                    .secondaryQuantity = meltTransaction.meltTemperatureKelvin,
                    .payloadChannelIndex = ledger.fissures.size(),
                };
                static_cast<void>(historyLedger->recordEvent(splashEvent));
            }
        }
    }
    if (!ledger.fissures.append(fissure).has_value()) {
        return;
    }
    registerVolumetricPlumeTrack(system, wave.eventIdentifier ^ 0xF155ULL, ruptureTimestamp,
                                 buildFissureVolumetricPlumeInstance(fissure, groundWorld,
                                                                     system.surfaceGravityMetersPerSecondSquared,
                                                                     atmosphericPressureScale));
    outcome.newlyOpenedFissures.push_back(OpenedSeismicFissureRecord{
        .fissure = fissure,
        .meltAvailability = melt,
        .meltTransaction = meltTransaction,
    });
    outcome.seismicLedgerChanged = true;
}

void commitNearFieldRockfallForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                    const surfaceBolides::ExactBolideTimestamp& triggerTimestamp,
                                    CoseismicRockfallSpawnResult rockfall,
                                    std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome,
                                    simulation::history::CausalHistoryLedger* historyLedger) {
    if (ledgerContainsRockfallCarveIdentifier(system, mutableLedger, rockfall.carveEdit.eventIdentifier)) {
        return;
    }
    ensureEarthquakeHistoryEventRecorded(system, wave, historyLedger);
    auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
    rockfall.carveEdit.causeEventIdentifier = wave.historyEventIdentifier;
    if (historyLedger != nullptr) {
        const simulation::history::HistoryEventRecord rockfallEvent{
            .causeEventIdentifier = wave.historyEventIdentifier,
            .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
            .eventKind = simulation::history::HistoryEventKind::RockfallTrigger,
            .position =
                simulation::history::HistoryPosition{
                    .runIdentifier = system.sourceRunIdentity,
                    .exactTimeSeconds = simulation::time::ExactSeconds{triggerTimestamp.wholeSeconds},
                    .clockModeIdentifier = 1U,
                },
            .carrier =
                simulation::history::CarrierReference{
                    .carrierKind = simulation::history::CarrierKind::SurfaceTile,
                    .localIndex = wave.sourceSurfaceCellIndex,
                },
            .primaryQuantity = rockfall.carveEdit.totalCarvedVolumeCubicMeters,
            .secondaryQuantity = static_cast<double>(rockfall.carveEdit.maximumRemovedHeightMeters),
            .payloadChannelIndex = ledger.rockfallCarves.size(),
        };
        if (const auto recordedRockfall = historyLedger->recordEvent(rockfallEvent); recordedRockfall) {
            rockfall.carveEdit.historyEventIdentifier = *recordedRockfall;
        }
    }
    const std::uint64_t boulderCauseIdentifier =
        rockfall.carveEdit.historyEventIdentifier != simulation::history::invalidHistoryEventIdentifier
            ? rockfall.carveEdit.historyEventIdentifier
            : wave.historyEventIdentifier;
    if (!ledger.rockfallCarves.append(std::move(rockfall.carveEdit)).has_value()) {
        return;
    }
    for (auto& boulder : rockfall.detachedBoulders) {
        boulder.causeHistoryEventIdentifier = boulderCauseIdentifier;
        if (system.rockfallBoulders.size() >= maximumActiveRockfallBoulders) {
            const auto evictedBoulder = system.rockfallBoulders.front();
            system.rockfallBoulders.erase(system.rockfallBoulders.begin());
            if (!evictedBoulder.settled) {
                commitLandedRockfallBoulderIntoLedger(ledger, evictedBoulder, system.planetRadiusMeters, historyLedger,
                                                      system.sourceRunIdentity);
            }
        }
        system.rockfallBoulders.push_back(std::move(boulder));
    }
    registerVolumetricPlumeTrack(system, wave.eventIdentifier ^ 0x40C6D057ULL, triggerTimestamp, rockfall.dustPlume);
    outcome.seismicLedgerChanged = true;
}

void evaluateCausalNearFieldFailuresForWave(
    LiveSeismicSystem& system, SeismicWaveEvent& wave, const surfaceBolides::ExactBolideTimestamp& previousTimestamp,
    const surfaceBolides::ExactBolideTimestamp& targetTimestamp, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief& relief, double atmosphericPressureScale,
    std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome,
    simulation::history::CausalHistoryLedger* historyLedger) {
    if (!(wave.seismicMomentNewtonMeters > 0.0)) {
        return;
    }
    const bool needFissureCheck = wave.sourceKind == SeismicEventSourceKind::TectonicFaultRupture &&
                                  !wave.triggeredNearFieldFissure &&
                                  !ledgerContainsFissureIdentifier(system, mutableLedger, wave.eventIdentifier);
    const bool needRockfallCheck =
        !wave.triggeredNearFieldRockfall &&
        !ledgerContainsRockfallCarveIdentifier(system, mutableLedger, wave.eventIdentifier ^ 0x40C6ULL);
    if (!needFissureCheck && !needRockfallCheck) {
        return;
    }

    const double epicenterLength = glm::length(wave.epicenterDirectionUnit);
    if (!(epicenterLength > 1.0e-9)) {
        return;
    }
    const SeismicWaveArrivalTimesSeconds epicenterArrivals = computeSeismicWaveArrivalTimesSeconds(wave, 0.0);
    const surfaceBolides::ExactBolideTimestamp primaryArrivalTimestamp =
        surfaceBolides::advanceBolideTimestamp(wave.originTimestamp, epicenterArrivals.primaryWaveSeconds);
    const surfaceBolides::ExactBolideTimestamp expiryTimestamp =
        surfaceBolides::advanceBolideTimestamp(wave.originTimestamp, wave.maximumPropagationLifetimeSeconds);
    const surfaceBolides::ExactBolideTimestamp windowStart =
        previousTimestamp > primaryArrivalTimestamp ? previousTimestamp : primaryArrivalTimestamp;
    const surfaceBolides::ExactBolideTimestamp windowEnd =
        targetTimestamp < expiryTimestamp ? targetTimestamp : expiryTimestamp;
    if (windowEnd < windowStart) {
        return;
    }

    const glm::dvec3 epicenterUnit = wave.epicenterDirectionUnit / epicenterLength;
    const glm::dvec3 projectedStrike =
        wave.strikeAxisUnit - glm::dot(wave.strikeAxisUnit, epicenterUnit) * epicenterUnit;
    const glm::dvec3 referenceAxis =
        std::abs(epicenterUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 chartEastUnit = glm::length(projectedStrike) > 1.0e-6
                                         ? glm::normalize(projectedStrike)
                                         : glm::normalize(glm::cross(referenceAxis, epicenterUnit));
    const glm::dvec3 chartSouthUnit = glm::cross(chartEastUnit, epicenterUnit);

    const LocalCrustalElasticProperties elastic = sampleLocalCrustalElasticProperties(snapshot, &relief, epicenterUnit);
    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);

    const double windowSpanSeconds =
        std::max(0.0, surfaceBolides::bolideTimestampDifferenceSeconds(windowEnd, windowStart));
    constexpr double maximumCausalSampleStepSeconds = 0.025;
    constexpr int maximumCausalSamplesPerStep = 128;
    const int sampleCount =
        windowSpanSeconds > 0.0
            ? std::clamp(static_cast<int>(std::ceil(windowSpanSeconds / maximumCausalSampleStepSeconds)), 1,
                         maximumCausalSamplesPerStep)
            : 1;

    struct CausalAccelerationCandidate {
        surfaceBolides::ExactBolideTimestamp sampleTimestamp{};
        double peakGroundAccelerationMetersPerSecondSquared = 0.0;
    };

    std::vector<CausalAccelerationCandidate> rockfallCandidates;
    double highestCandidateAcceleration = wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared;

    for (int sampleIndex = 1; sampleIndex <= sampleCount; ++sampleIndex) {
        const surfaceBolides::ExactBolideTimestamp sampleTimestamp =
            (sampleIndex == sampleCount) ? windowEnd
                                         : surfaceBolides::advanceBolideTimestamp(
                                               windowStart, (windowSpanSeconds * static_cast<double>(sampleIndex)) /
                                                                static_cast<double>(sampleCount));
        const SeismicGroundMotionSample sample = evaluateSingleSeismicWaveMotion(
            wave, sampleTimestamp, epicenterUnit, chartEastUnit, epicenterUnit, chartSouthUnit);
        if (needFissureCheck && !wave.triggeredNearFieldFissure &&
            (sample.peakGroundAccelerationMetersPerSecondSquared >=
                 fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
             sample.dynamicShearStressPascals >= effectiveFailureThreshold)) {
            commitNearFieldBrittleFissureForWave(system, wave, sampleTimestamp, snapshot, relief, epicenterUnit,
                                                 elastic, atmosphericPressureScale, mutableLedger, outcome,
                                                 historyLedger);
            wave.triggeredNearFieldFissure = true;
        }
        if (needRockfallCheck) {
            const double candidateThreshold = std::max(0.25, highestCandidateAcceleration + 1.0e-3);
            if (sample.peakGroundAccelerationMetersPerSecondSquared > candidateThreshold) {
                highestCandidateAcceleration = sample.peakGroundAccelerationMetersPerSecondSquared;
                rockfallCandidates.push_back(CausalAccelerationCandidate{
                    .sampleTimestamp = sampleTimestamp,
                    .peakGroundAccelerationMetersPerSecondSquared = sample.peakGroundAccelerationMetersPerSecondSquared,
                });
            }
        }
        if ((!needFissureCheck || wave.triggeredNearFieldFissure) && !needRockfallCheck) {
            break;
        }
    }

    if (!needRockfallCheck || rockfallCandidates.empty()) {
        return;
    }
    const auto probeRockfallAtCandidate = [&](const CausalAccelerationCandidate& candidate) {
        return triggerCoseismicNewmarkRockfall(
            wave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, candidate.sampleTimestamp, epicenterUnit,
            candidate.peakGroundAccelerationMetersPerSecondSquared, system.planetRadiusMeters,
            system.surfaceGravityMetersPerSecondSquared, atmosphericPressureScale, elastic, relief);
    };
    CoseismicRockfallSpawnResult latestRockfall = probeRockfallAtCandidate(rockfallCandidates.back());
    if (!latestRockfall.triggered) {
        wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared =
            rockfallCandidates.back().peakGroundAccelerationMetersPerSecondSquared;
        return;
    }
    std::size_t lowerIndex = 0U;
    std::size_t upperIndex = rockfallCandidates.size() - 1U;
    CoseismicRockfallSpawnResult earliestRockfall = std::move(latestRockfall);
    while (lowerIndex < upperIndex) {
        const std::size_t middleIndex = lowerIndex + (upperIndex - lowerIndex) / 2U;
        CoseismicRockfallSpawnResult probeResult = probeRockfallAtCandidate(rockfallCandidates[middleIndex]);
        if (probeResult.triggered) {
            earliestRockfall = std::move(probeResult);
            upperIndex = middleIndex;
        } else {
            lowerIndex = middleIndex + 1U;
        }
    }
    const auto& winningCandidate = rockfallCandidates[upperIndex];
    wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared =
        winningCandidate.peakGroundAccelerationMetersPerSecondSquared;
    commitNearFieldRockfallForWave(system, wave, winningCandidate.sampleTimestamp, std::move(earliestRockfall),
                                   mutableLedger, outcome, historyLedger);
    wave.triggeredNearFieldRockfall = true;
}

void advanceRockfallBouldersAndPlumes(LiveSeismicSystem& system,
                                      const surfaceBolides::ExactBolideTimestamp& evaluationTimestamp,
                                      std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                      LiveSeismicStepOutcome& outcome,
                                      simulation::history::CausalHistoryLedger* historyLedger) {
    for (auto& boulder : system.rockfallBoulders) {
        boulder.ageSeconds = std::max(
            0.0, surfaceBolides::bolideTimestampDifferenceSeconds(evaluationTimestamp, boulder.launchTimestamp));
        const double flightTime = std::min(boulder.ageSeconds, boulder.flightDurationSeconds);
        boulder.worldPositionMeters =
            boulder.launchWorldPositionMeters + boulder.launchVelocityWorldMetersPerSecond * flightTime +
            0.5 * boulder.gravityAccelerationWorldMetersPerSecondSquared * (flightTime * flightTime);
        boulder.worldVelocityMetersPerSecond = boulder.launchVelocityWorldMetersPerSecond +
                                               boulder.gravityAccelerationWorldMetersPerSecondSquared * flightTime;
        if (boulder.ageSeconds >= boulder.flightDurationSeconds) {
            auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
            commitLandedRockfallBoulderIntoLedger(ledger, boulder, system.planetRadiusMeters, historyLedger,
                                                  system.sourceRunIdentity);
            boulder.settled = true;
            outcome.seismicLedgerChanged = true;
        }
    }
    std::erase_if(system.rockfallBoulders, [](const auto& boulder) noexcept {
        return boulder.settled;
    });
    for (auto& plume : system.activePlumes) {
        plume.instance.elapsedAgeSeconds = static_cast<float>(
            std::max(0.0, surfaceBolides::bolideTimestampDifferenceSeconds(evaluationTimestamp, plume.spawnTimestamp)));
    }
    std::erase_if(system.activePlumes, [](const ActiveVolumetricPlumeTrack& track) noexcept {
        return track.instance.elapsedAgeSeconds >= track.instance.totalLifetimeSeconds;
    });
}

} // namespace

LiveSeismicStepOutcome injectPhysicalNearFieldSeismicEvent(LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent,
                                                           const planetRun::Snapshot* snapshot,
                                                           const surfaceExplorer::SurfaceRelief& relief,
                                                           const glm::dvec3& observerDirectionUnit,
                                                           double atmosphericPressureScale, bool allowGroundFissure,
                                                           bool allowNewmarkRockfall,
                                                           simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;
    registerSeismicWaveEvent(system, waveEvent);
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    auto& registeredWave = system.activeWaves.back();
    ensureEarthquakeHistoryEventRecorded(system, registeredWave, effectiveHistoryLedger);
    outcome.newlyActivatedWaves.push_back(registeredWave);
    registeredWave.triggeredNearFieldFissure = true;
    registeredWave.triggeredNearFieldRockfall = true;
    const double peakAcceleration = std::max(2.5, 0.45 * std::pow(10.0, 0.35 * (waveEvent.momentMagnitude - 3.0)));
    const double dynamicStress =
        waveEvent.crustDensityKilogramsPerCubicMeter * waveEvent.shearWaveSpeedMetersPerSecond * 0.45;
    const glm::dvec3 targetDirection = glm::normalize(observerDirectionUnit);
    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(snapshot, &relief, targetDirection);
    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);
    if (allowGroundFissure && (peakAcceleration >= fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
                               dynamicStress >= effectiveFailureThreshold)) {
        commitNearFieldBrittleFissureForWave(system, registeredWave, system.currentTimestamp, snapshot, relief,
                                             targetDirection, elastic, atmosphericPressureScale, mutableLedger, outcome,
                                             effectiveHistoryLedger);
    }
    if (allowNewmarkRockfall && peakAcceleration > 0.25) {
        registeredWave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared = peakAcceleration;
        CoseismicRockfallSpawnResult rockfall = triggerCoseismicNewmarkRockfall(
            registeredWave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, system.currentTimestamp, targetDirection,
            peakAcceleration, system.planetRadiusMeters, system.surfaceGravityMetersPerSecondSquared,
            atmosphericPressureScale, elastic, relief);
        if (rockfall.triggered) {
            commitNearFieldRockfallForWave(system, registeredWave, system.currentTimestamp, std::move(rockfall),
                                           mutableLedger, outcome, effectiveHistoryLedger);
        }
    }
    if (mutableLedger) {
        ++mutableLedger->ledgerRevision;
        mutableLedger->currentTimestamp = system.currentTimestamp;
        system.seismicLedger = std::move(mutableLedger);
        ++system.visualRevision;
    }
    return outcome;
}

LiveSeismicStepOutcome catchUpLiveSeismicHistoryAtRegion(
    LiveSeismicSystem& system, const surfaceBolides::ExactBolideTimestamp& historyStartTimestamp,
    const surfaceBolides::ExactBolideTimestamp& targetTimestamp, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief& relief, const glm::dvec3& regionDirectionUnit,
    double atmosphericPressureScale, simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    if (!system.initialized || !(historyStartTimestamp < targetTimestamp)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const double regionLength = glm::length(regionDirectionUnit);
    const glm::dvec3 normalizedRegion = (std::isfinite(regionLength) && regionLength > 1.0e-9)
                                            ? (regionDirectionUnit / regionLength)
                                            : glm::dvec3{0.0, 1.0, 0.0};

    if (!system.hasCaughtUpRegion || system.caughtUpRegionsRunIdentity != system.sourceRunIdentity) {
        system.caughtUpRegionRecords.clear();
        system.caughtUpRegionsRunIdentity = system.sourceRunIdentity;
    }

    constexpr double exactSameRegionToleranceMeters = 100.0;
    SeismicRegionCatchUpRecord* matchedRegionRecord = nullptr;
    for (auto& record : system.caughtUpRegionRecords) {
        const double distanceMeters =
            system.planetRadiusMeters *
            std::acos(std::clamp(glm::dot(normalizedRegion, record.regionDirectionUnit), -1.0, 1.0));
        if (distanceMeters <= exactSameRegionToleranceMeters) {
            matchedRegionRecord = &record;
            break;
        }
    }

    surfaceBolides::ExactBolideTimestamp effectiveStart = historyStartTimestamp;
    if (matchedRegionRecord != nullptr && matchedRegionRecord->lastProcessedTimestamp > effectiveStart &&
        matchedRegionRecord->lastProcessedTimestamp <= targetTimestamp) {
        effectiveStart = matchedRegionRecord->lastProcessedTimestamp;
    }

    // Separate permanent coseismic terrain scars (replayed across the full elapsed interval in deterministic batches
    // and deduplicated by event ID) from transient shaking waves (kept strictly within a short rolling horizon).
    constexpr double permanentScarBatchDurationSeconds = 3'600.0;
    constexpr double transientSeismicWaveHorizonSeconds = 300.0;
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    surfaceBolides::ExactBolideTimestamp batchStart = effectiveStart;
    while (batchStart < targetTimestamp) {
        const surfaceBolides::ExactBolideTimestamp nextBatch =
            surfaceBolides::advanceBolideTimestamp(batchStart, permanentScarBatchDurationSeconds);
        const surfaceBolides::ExactBolideTimestamp batchEnd = nextBatch < targetTimestamp ? nextBatch : targetTimestamp;
        const auto historicalEvents = generateTectonicSeismicEventsInInterval(
            system.planetSeed, batchStart, batchEnd, snapshot, &relief, normalizedRegion, system.planetRadiusMeters);

        for (SeismicWaveEvent wave : historicalEvents) {
            if (hasProcessedTectonicSeismicEvent(system, wave.eventIdentifier)) {
                continue;
            }
            recordProcessedTectonicSeismicEvent(system, wave.eventIdentifier);
            ensureEarthquakeHistoryEventRecorded(system, wave, effectiveHistoryLedger);
            system.latestStrongestMagnitude = std::max(system.latestStrongestMagnitude, wave.momentMagnitude);

            // Step the wave across its causal near-field window in canonical integer-second slices matching 1 s live
            // stepping bit-for-bit.
            const surfaceBolides::ExactBolideTimestamp expiryTimestamp =
                surfaceBolides::advanceBolideTimestamp(wave.originTimestamp, wave.maximumPropagationLifetimeSeconds);
            const surfaceBolides::ExactBolideTimestamp evaluationEnd =
                targetTimestamp < expiryTimestamp ? targetTimestamp : expiryTimestamp;
            surfaceBolides::ExactBolideTimestamp sliceStart = wave.originTimestamp;
            while (sliceStart < evaluationEnd) {
                const surfaceBolides::ExactBolideTimestamp nextSlice{sliceStart.wholeSeconds + 1, 0.0};
                const surfaceBolides::ExactBolideTimestamp sliceEnd =
                    nextSlice < evaluationEnd ? nextSlice : evaluationEnd;
                evaluateCausalNearFieldFailuresForWave(system, wave, sliceStart, sliceEnd, snapshot, relief,
                                                       atmosphericPressureScale, mutableLedger, outcome,
                                                       effectiveHistoryLedger);
                sliceStart = sliceEnd;
            }
            const double waveAgeAtTargetSeconds =
                surfaceBolides::bolideTimestampDifferenceSeconds(targetTimestamp, wave.originTimestamp);
            if (targetTimestamp < expiryTimestamp && waveAgeAtTargetSeconds <= transientSeismicWaveHorizonSeconds) {
                registerSeismicWaveEvent(system, wave);
                outcome.newlyActivatedWaves.push_back(wave);
            }
        }

        advanceRockfallBouldersAndPlumes(system, batchEnd, mutableLedger, outcome, effectiveHistoryLedger);
        batchStart = batchEnd;
    }

    // Settle all historical rockfall boulders whose flight completed by targetTimestamp into permanent talus.
    advanceRockfallBouldersAndPlumes(system, targetTimestamp, mutableLedger, outcome, effectiveHistoryLedger);

    if (matchedRegionRecord != nullptr) {
        if (matchedRegionRecord->lastProcessedTimestamp < targetTimestamp) {
            matchedRegionRecord->lastProcessedTimestamp = targetTimestamp;
        }
    } else {
        static_cast<void>(system.caughtUpRegionRecords.append(SeismicRegionCatchUpRecord{
            .regionDirectionUnit = normalizedRegion,
            .lastProcessedTimestamp = targetTimestamp,
        }));
    }

    if (system.currentTimestamp < targetTimestamp) {
        system.currentTimestamp = targetTimestamp;
    }
    system.lastCatchUpRegionDirectionUnit = normalizedRegion;
    system.hasCaughtUpRegion = true;

    if (mutableLedger) {
        if (outcome.seismicLedgerChanged) {
            ++mutableLedger->ledgerRevision;
        }
        mutableLedger->currentTimestamp = system.currentTimestamp;
        system.seismicLedger = std::move(mutableLedger);
        ++system.visualRevision;
    }
    return outcome;
}

LiveSeismicStepOutcome advanceLiveSeismicSystem(LiveSeismicSystem& system,
                                                const surfaceBolides::ExactBolideTimestamp& targetTimestamp,
                                                const planetRun::Snapshot* snapshot,
                                                const surfaceExplorer::SurfaceRelief& relief,
                                                const surfaceExplorer::SurfaceExplorer& explorer,
                                                double atmosphericPressureScale,
                                                simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    const double deltaSeconds =
        surfaceBolides::bolideTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(deltaSeconds > 0.0)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const surfaceBolides::ExactBolideTimestamp previousTimestamp = system.currentTimestamp;
    const std::int64_t previousThermalBucket = computeFissureThermalBucket(previousTimestamp);
    const bool wasWarmBefore = anyLiveSeismicFissureVisiblyIncandescent(system.seismicLedger.get(), previousTimestamp);
    const glm::dvec3 observerDirection = surfaceExplorer::surfaceGroundDirection(explorer, system.planetRadiusMeters);

    const auto generatedEvents =
        generateTectonicSeismicEventsInInterval(system.planetSeed, previousTimestamp, targetTimestamp, snapshot,
                                                &relief, observerDirection, system.planetRadiusMeters);
    for (SeismicWaveEvent wave : generatedEvents) {
        if (!hasProcessedTectonicSeismicEvent(system, wave.eventIdentifier)) {
            recordProcessedTectonicSeismicEvent(system, wave.eventIdentifier);
            ensureEarthquakeHistoryEventRecorded(system, wave, effectiveHistoryLedger);
            registerSeismicWaveEvent(system, wave);
            outcome.newlyActivatedWaves.push_back(wave);
        }
    }

    system.currentTimestamp = targetTimestamp;

    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    for (auto& wave : system.activeWaves) {
        evaluateCausalNearFieldFailuresForWave(system, wave, previousTimestamp, targetTimestamp, snapshot, relief,
                                               atmosphericPressureScale, mutableLedger, outcome,
                                               effectiveHistoryLedger);
    }

    std::erase_if(system.activeWaves, [&](const SeismicWaveEvent& wave) noexcept {
        return surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, wave.originTimestamp) >
               wave.maximumPropagationLifetimeSeconds;
    });

    system.latestObserverGroundMotion = evaluateSuperposedSeismicGroundMotion(
        system.activeWaves, system.currentTimestamp, explorer, system.planetRadiusMeters);

    advanceRockfallBouldersAndPlumes(system, system.currentTimestamp, mutableLedger, outcome, effectiveHistoryLedger);

    if (outcome.seismicLedgerChanged) {
        auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
        ++ledger.ledgerRevision;
        ledger.currentTimestamp = system.currentTimestamp;
    }

    const std::int64_t nextThermalBucket = computeFissureThermalBucket(system.currentTimestamp);
    const LiveSeismicLedger* activeLedger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    const bool isWarmNow = anyLiveSeismicFissureVisiblyIncandescent(activeLedger, system.currentTimestamp);
    const bool cooledBelow = wasWarmBefore && !isWarmNow;
    if (mutableLedger || isWarmNow || cooledBelow) {
        auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
        ledger.currentTimestamp = system.currentTimestamp;
        if ((isWarmNow && nextThermalBucket > previousThermalBucket) || cooledBelow) {
            ++ledger.thermalBucketRevision;
            outcome.thermalCoolingBucketChanged = true;
        }
        system.seismicLedger = std::move(mutableLedger);
    }

    if (!system.activeWaves.empty() || !system.rockfallBoulders.empty() || !system.activePlumes.empty() ||
        outcome.seismicLedgerChanged || outcome.thermalCoolingBucketChanged) {
        ++system.visualRevision;
    }
    return outcome;
}

} // namespace derivean::engine::seismicMechanics
