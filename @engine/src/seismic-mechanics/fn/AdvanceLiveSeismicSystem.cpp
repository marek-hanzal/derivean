// Cohesive live seismic system stepper (382 lines): advances world-fixed seismic waves, strictly causal near-field
// fissures & Newmark rockfalls (zero future lookahead), donor-backed melt tracking, boulder settling, and plumes.
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"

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

void commitNearFieldBrittleFissureForWave(
    LiveSeismicSystem& system, const SeismicWaveEvent& wave,
    const surfaceBolides::ExactBolideTimestamp& ruptureTimestamp, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief& relief, const glm::dvec3& targetDirectionUnit,
    const LocalCrustalElasticProperties& elasticProperties, double atmosphericPressureScale,
    std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome) {
    const AuthoritativeMeltAvailabilitySample melt =
        sampleAuthoritativeShallowMeltAvailability(snapshot, &relief, targetDirectionUnit);
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, targetDirectionUnit, hint);
    const double groundElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
    const glm::dvec3 groundWorld = targetDirectionUnit * (system.planetRadiusMeters + groundElevationMeters);
    const double fissureFloorAreaSquareMeters = computeBrittleFissureFloorAreaSquareMeters(wave.momentMagnitude);
    const ConservedFissureMeltTransaction meltTransaction =
        withdrawSubsurfaceMeltFromDonorLedger(system.subsurfaceMeltDonors, melt, fissureFloorAreaSquareMeters);
    const PersistentSeismicFissureEdit fissure = buildBrittleSeismicFissureEdit(
        wave.eventIdentifier, ruptureTimestamp, targetDirectionUnit, wave.strikeAxisUnit, system.planetRadiusMeters,
        wave.momentMagnitude, elasticProperties, melt, &meltTransaction);
    auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
    if (ledger.fissures.size() >= maximumPersistentSeismicFissures) {
        ledger.fissures.erase(ledger.fissures.begin());
    }
    ledger.fissures.push_back(fissure);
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

void commitNearFieldRockfallForWave(LiveSeismicSystem& system, const SeismicWaveEvent& wave,
                                    const surfaceBolides::ExactBolideTimestamp& triggerTimestamp,
                                    CoseismicRockfallSpawnResult rockfall,
                                    std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                    LiveSeismicStepOutcome& outcome) {
    auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
    ledger.rockfallCarves.push_back(std::move(rockfall.carveEdit));
    for (auto& boulder : rockfall.detachedBoulders) {
        if (system.rockfallBoulders.size() >= maximumActiveRockfallBoulders) {
            const auto evictedBoulder = system.rockfallBoulders.front();
            system.rockfallBoulders.erase(system.rockfallBoulders.begin());
            if (!evictedBoulder.settled) {
                commitLandedRockfallBoulderIntoLedger(ledger, evictedBoulder, system.planetRadiusMeters);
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
    std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome) {
    if (!(wave.seismicMomentNewtonMeters > 0.0)) {
        return;
    }
    const bool needFissureCheck =
        wave.sourceKind == SeismicEventSourceKind::TectonicFaultRupture && !wave.triggeredNearFieldFissure;
    const std::size_t currentCarveCount =
        mutableLedger ? mutableLedger->rockfallCarves.size()
                      : (system.seismicLedger ? system.seismicLedger->rockfallCarves.size() : 0U);
    const bool needRockfallCheck =
        !wave.triggeredNearFieldRockfall && currentCarveCount < maximumPersistentRockfallCarves;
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
                                                 elastic, atmosphericPressureScale, mutableLedger, outcome);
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
                                   mutableLedger, outcome);
    wave.triggeredNearFieldRockfall = true;
}

} // namespace

LiveSeismicStepOutcome injectPhysicalNearFieldSeismicEvent(LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent,
                                                           const planetRun::Snapshot* snapshot,
                                                           const surfaceExplorer::SurfaceRelief& relief,
                                                           const glm::dvec3& observerDirectionUnit,
                                                           double atmosphericPressureScale, bool allowGroundFissure,
                                                           bool allowNewmarkRockfall) {
    LiveSeismicStepOutcome outcome{};
    registerSeismicWaveEvent(system, waveEvent);
    outcome.newlyActivatedWaves.push_back(waveEvent);
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    auto& registeredWave = system.activeWaves.back();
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
                                             targetDirection, elastic, atmosphericPressureScale, mutableLedger,
                                             outcome);
    }
    const std::size_t currentCarveCount =
        mutableLedger ? mutableLedger->rockfallCarves.size()
                      : (system.seismicLedger ? system.seismicLedger->rockfallCarves.size() : 0U);
    if (allowNewmarkRockfall && peakAcceleration > 0.25 && currentCarveCount < maximumPersistentRockfallCarves) {
        registeredWave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared = peakAcceleration;
        CoseismicRockfallSpawnResult rockfall = triggerCoseismicNewmarkRockfall(
            registeredWave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, system.currentTimestamp, targetDirection,
            peakAcceleration, system.planetRadiusMeters, system.surfaceGravityMetersPerSecondSquared,
            atmosphericPressureScale, elastic, relief);
        if (rockfall.triggered) {
            commitNearFieldRockfallForWave(system, registeredWave, system.currentTimestamp, std::move(rockfall),
                                           mutableLedger, outcome);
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

LiveSeismicStepOutcome advanceLiveSeismicSystem(LiveSeismicSystem& system,
                                                const surfaceBolides::ExactBolideTimestamp& targetTimestamp,
                                                const planetRun::Snapshot* snapshot,
                                                const surfaceExplorer::SurfaceRelief& relief,
                                                const surfaceExplorer::SurfaceExplorer& explorer,
                                                double atmosphericPressureScale) {
    LiveSeismicStepOutcome outcome{};
    const double deltaSeconds =
        surfaceBolides::bolideTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(deltaSeconds > 0.0)) {
        return outcome;
    }

    const surfaceBolides::ExactBolideTimestamp previousTimestamp = system.currentTimestamp;
    const std::int64_t previousThermalBucket = computeFissureThermalBucket(previousTimestamp);
    const bool wasWarmBefore = anyLiveSeismicFissureVisiblyIncandescent(system.seismicLedger.get(), previousTimestamp);
    const glm::dvec3 observerDirection = surfaceExplorer::surfaceGroundDirection(explorer, system.planetRadiusMeters);

    const auto generatedEvents =
        generateTectonicSeismicEventsInInterval(system.planetSeed, previousTimestamp, targetTimestamp, snapshot,
                                                &relief, observerDirection, system.planetRadiusMeters);
    for (const auto& wave : generatedEvents) {
        if (std::ranges::find(system.processedTectonicEventIdentifiers, wave.eventIdentifier) ==
            system.processedTectonicEventIdentifiers.end()) {
            if (system.processedTectonicEventIdentifiers.size() >= maximumProcessedSeismicEventIdentifiers) {
                system.processedTectonicEventIdentifiers.erase(system.processedTectonicEventIdentifiers.begin());
            }
            system.processedTectonicEventIdentifiers.push_back(wave.eventIdentifier);
            registerSeismicWaveEvent(system, wave);
            outcome.newlyActivatedWaves.push_back(wave);
        }
    }

    system.currentTimestamp = targetTimestamp;

    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    for (auto& wave : system.activeWaves) {
        evaluateCausalNearFieldFailuresForWave(system, wave, previousTimestamp, targetTimestamp, snapshot, relief,
                                               atmosphericPressureScale, mutableLedger, outcome);
    }

    std::erase_if(system.activeWaves, [&](const SeismicWaveEvent& wave) noexcept {
        return surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, wave.originTimestamp) >
               wave.maximumPropagationLifetimeSeconds;
    });

    system.latestObserverGroundMotion = evaluateSuperposedSeismicGroundMotion(
        system.activeWaves, system.currentTimestamp, explorer, system.planetRadiusMeters);

    for (auto& boulder : system.rockfallBoulders) {
        boulder.ageSeconds = std::max(
            0.0, surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, boulder.launchTimestamp));
        const double flightTime = std::min(boulder.ageSeconds, boulder.flightDurationSeconds);
        boulder.worldPositionMeters =
            boulder.launchWorldPositionMeters + boulder.launchVelocityWorldMetersPerSecond * flightTime +
            0.5 * boulder.gravityAccelerationWorldMetersPerSecondSquared * (flightTime * flightTime);
        boulder.worldVelocityMetersPerSecond = boulder.launchVelocityWorldMetersPerSecond +
                                               boulder.gravityAccelerationWorldMetersPerSecondSquared * flightTime;
        if (boulder.ageSeconds >= boulder.flightDurationSeconds) {
            auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
            commitLandedRockfallBoulderIntoLedger(ledger, boulder, system.planetRadiusMeters);
            boulder.settled = true;
            outcome.seismicLedgerChanged = true;
        }
    }
    std::erase_if(system.rockfallBoulders, [](const auto& boulder) noexcept {
        return boulder.settled;
    });

    for (auto& plume : system.activePlumes) {
        plume.instance.elapsedAgeSeconds = static_cast<float>(std::max(
            0.0, surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, plume.spawnTimestamp)));
    }
    std::erase_if(system.activePlumes, [](const ActiveVolumetricPlumeTrack& track) noexcept {
        return track.instance.elapsedAgeSeconds >= track.instance.totalLifetimeSeconds;
    });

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
