#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/InternalLiveSeismicHelpers.hpp"

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::engine::seismicMechanics {
namespace detail {

void evaluateCausalNearFieldFailuresForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                            const liveSurfaceTime::ExactLiveSurfaceTimestamp& previousTimestamp,
                                            const liveSurfaceTime::ExactLiveSurfaceTimestamp& targetTimestamp,
                                            const planetRun::Snapshot* snapshot,
                                            const surfaceExplorer::SurfaceRelief& relief,
                                            double atmosphericPressureScale,
                                            std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                            LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext) {
    if (batchContext.failed || !(wave.seismicMomentNewtonMeters > 0.0)) {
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
    const liveSurfaceTime::ExactLiveSurfaceTimestamp primaryArrivalTimestamp =
        liveSurfaceTime::advanceLiveSurfaceTimestamp(wave.originTimestamp, epicenterArrivals.primaryWaveSeconds);
    const liveSurfaceTime::ExactLiveSurfaceTimestamp expiryTimestamp =
        liveSurfaceTime::advanceLiveSurfaceTimestamp(wave.originTimestamp, wave.maximumPropagationLifetimeSeconds);
    const liveSurfaceTime::ExactLiveSurfaceTimestamp windowStart =
        previousTimestamp > primaryArrivalTimestamp ? previousTimestamp : primaryArrivalTimestamp;
    const liveSurfaceTime::ExactLiveSurfaceTimestamp windowEnd =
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
        std::max(0.0, liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(windowEnd, windowStart));
    constexpr double maximumCausalSampleStepSeconds = 0.025;
    constexpr int maximumCausalSamplesPerStep = 128;
    const int sampleCount =
        windowSpanSeconds > 0.0
            ? std::clamp(static_cast<int>(std::ceil(windowSpanSeconds / maximumCausalSampleStepSeconds)), 1,
                         maximumCausalSamplesPerStep)
            : 1;

    struct CausalAccelerationCandidate {
        liveSurfaceTime::ExactLiveSurfaceTimestamp sampleTimestamp{};
        double peakGroundAccelerationMetersPerSecondSquared = 0.0;
    };

    std::vector<CausalAccelerationCandidate> rockfallCandidates;
    double highestCandidateAcceleration = wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared;

    for (int sampleIndex = 1; sampleIndex <= sampleCount; ++sampleIndex) {
        const liveSurfaceTime::ExactLiveSurfaceTimestamp sampleTimestamp =
            (sampleIndex == sampleCount) ? windowEnd
                                         : liveSurfaceTime::advanceLiveSurfaceTimestamp(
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
                                                 batchContext);
            if (batchContext.failed) {
                return;
            }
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

    if (batchContext.failed || !needRockfallCheck || rockfallCandidates.empty()) {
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
    commitNearFieldRockfallForWave(system, wave, winningCandidate.sampleTimestamp, &relief, std::move(earliestRockfall),
                                   mutableLedger, outcome, batchContext);
    if (!batchContext.failed) {
        wave.triggeredNearFieldRockfall = true;
    }
}

} // namespace detail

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
    const detail::SeismicStepRollbackSnapshot rollbackSnapshot = detail::captureSeismicStepRollbackSnapshot(system);
    detail::SeismicHistoryBatchContext batchContext{};

    registerSeismicWaveEvent(system, waveEvent);
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    auto& registeredWave = system.activeWaves.back();
    const std::size_t waveBatchIndex =
        detail::ensureEarthquakeHistoryEventQueued(system, registeredWave, outcome, batchContext);
    const std::size_t newlyActivatedIndex = outcome.newlyActivatedWaves.size();
    outcome.newlyActivatedWaves.push_back(registeredWave);
    detail::bindNewlyActivatedWaveToBatch(outcome, newlyActivatedIndex, waveBatchIndex);
    registeredWave.triggeredNearFieldFissure = true;
    registeredWave.triggeredNearFieldRockfall = true;

    const glm::dvec3 targetDirection = glm::normalize(observerDirectionUnit);
    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(snapshot, &relief, targetDirection);
    const double epicenterLength = glm::length(waveEvent.epicenterDirectionUnit);
    const glm::dvec3 epicenterUnit = (std::isfinite(epicenterLength) && epicenterLength > 1.0e-9)
                                         ? (waveEvent.epicenterDirectionUnit / epicenterLength)
                                         : targetDirection;
    const double planetRadiusMeters = std::max(waveEvent.planetRadiusMeters, system.planetRadiusMeters);
    const double epicentralAngleRadians = std::acos(std::clamp(glm::dot(targetDirection, epicenterUnit), -1.0, 1.0));
    const double epicentralDistanceMeters = planetRadiusMeters * epicentralAngleRadians;
    const double hypocentralDistanceMeters =
        std::hypot(epicentralDistanceMeters, std::max(waveEvent.hypocenterDepthMeters, 5.0));
    const double referenceNearFieldRadiusMeters = std::max(0.5 * waveEvent.faultLengthMeters, 1'000.0);
    const double distanceAttenuation =
        referenceNearFieldRadiusMeters / std::max(hypocentralDistanceMeters, referenceNearFieldRadiusMeters);
    const double peakAcceleration =
        (waveEvent.seismicMomentNewtonMeters > 0.0 && std::isfinite(waveEvent.momentMagnitude))
            ? std::clamp(0.45 * std::pow(10.0, 0.35 * (waveEvent.momentMagnitude - 3.0)) * distanceAttenuation, 0.0,
                         25.0)
            : 0.0;
    const double dominantFrequencyHertz = std::clamp(waveEvent.dominantFrequencyHertz, 0.5, 12.0);
    const double peakVelocityMetersPerSecond = peakAcceleration / (2.0 * std::numbers::pi * dominantFrequencyHertz);
    const bool supportsShearWaves = elastic.shearModulusPascals > 0.0 &&
                                    std::isfinite(waveEvent.shearWaveSpeedMetersPerSecond) &&
                                    waveEvent.shearWaveSpeedMetersPerSecond > 1.0e-3;
    const double dynamicStress = supportsShearWaves
                                     ? (std::max(waveEvent.crustDensityKilogramsPerCubicMeter, 1'000.0) *
                                        waveEvent.shearWaveSpeedMetersPerSecond * peakVelocityMetersPerSecond)
                                     : 0.0;
    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);
    if (allowGroundFissure && elastic.shearModulusPascals > 0.0 &&
        (peakAcceleration >= fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
         dynamicStress >= effectiveFailureThreshold)) {
        detail::commitNearFieldBrittleFissureForWave(system, registeredWave, system.currentTimestamp, snapshot, relief,
                                                     targetDirection, elastic, atmosphericPressureScale, mutableLedger,
                                                     outcome, batchContext);
    }
    if (!batchContext.failed && allowNewmarkRockfall && elastic.shearModulusPascals > 0.0 && peakAcceleration > 0.25) {
        registeredWave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared = peakAcceleration;
        CoseismicRockfallSpawnResult rockfall = triggerCoseismicNewmarkRockfall(
            registeredWave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, system.currentTimestamp, targetDirection,
            peakAcceleration, system.planetRadiusMeters, system.surfaceGravityMetersPerSecondSquared,
            atmosphericPressureScale, elastic, relief);
        if (rockfall.triggered) {
            detail::commitNearFieldRockfallForWave(system, registeredWave, system.currentTimestamp, &relief,
                                                   std::move(rockfall), mutableLedger, outcome, batchContext);
        }
    }
    const bool hasLedgerUpdate = mutableLedger != nullptr;
    if (mutableLedger) {
        ++mutableLedger->ledgerRevision;
        mutableLedger->currentTimestamp = system.currentTimestamp;
    }
    static_cast<void>(detail::finalizeDirectHistoryLedgerCommit(system, outcome, rollbackSnapshot, batchContext,
                                                                effectiveHistoryLedger, mutableLedger, hasLedgerUpdate,
                                                                hasLedgerUpdate));
    return outcome;
}

} // namespace derivean::engine::seismicMechanics
