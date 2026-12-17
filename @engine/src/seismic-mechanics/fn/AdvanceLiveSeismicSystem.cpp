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

void triggerNearFieldFissureAndRockfallForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                               const planetRun::Snapshot* snapshot,
                                               const surfaceExplorer::SurfaceRelief& relief,
                                               const glm::dvec3& observerDirectionUnit, double observedPeakAcceleration,
                                               double observedDynamicStressPascals, double atmosphericPressureScale,
                                               bool allowGroundFissure, bool allowNewmarkRockfall,
                                               std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                               LiveSeismicStepOutcome& outcome) {
    wave.triggeredNearFieldEffects = true;
    const glm::dvec3 targetDirection = glm::normalize(observerDirectionUnit);
    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(snapshot, &relief, targetDirection);
    const AuthoritativeMeltAvailabilitySample melt =
        sampleAuthoritativeShallowMeltAvailability(snapshot, &relief, targetDirection);

    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);
    const bool fissureTriggered =
        allowGroundFissure && (observedPeakAcceleration >= fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
                               observedDynamicStressPascals >= effectiveFailureThreshold);
    if (fissureTriggered) {
        std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, targetDirection, hint);
        const double groundElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
        const glm::dvec3 groundWorld = targetDirection * (system.planetRadiusMeters + groundElevationMeters);
        const PersistentSeismicFissureEdit fissure = buildBrittleSeismicFissureEdit(
            wave.eventIdentifier, system.currentTimestamp, targetDirection, wave.strikeAxisUnit,
            system.planetRadiusMeters, wave.momentMagnitude, elastic, melt);
        auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
        if (ledger.fissures.size() >= maximumPersistentSeismicFissures) {
            ledger.fissures.erase(ledger.fissures.begin());
        }
        ledger.fissures.push_back(fissure);
        registerVolumetricPlumeTrack(system, wave.eventIdentifier ^ 0xF155ULL, system.currentTimestamp,
                                     buildFissureVolumetricPlumeInstance(fissure, groundWorld,
                                                                         system.surfaceGravityMetersPerSecondSquared,
                                                                         atmosphericPressureScale));
        outcome.newlyOpenedFissures.emplace_back(fissure, melt);
        outcome.seismicLedgerChanged = true;
    }

    if (allowNewmarkRockfall && observedPeakAcceleration > 0.25) {
        CoseismicRockfallSpawnResult rockfall = triggerCoseismicNewmarkRockfall(
            wave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, system.currentTimestamp, targetDirection,
            observedPeakAcceleration, system.planetRadiusMeters, system.surfaceGravityMetersPerSecondSquared,
            atmosphericPressureScale, elastic, relief);
        if (rockfall.triggered) {
            auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
            if (ledger.rockfallCarves.size() >= maximumPersistentRockfallCarves) {
                ledger.rockfallCarves.erase(ledger.rockfallCarves.begin());
            }
            ledger.rockfallCarves.push_back(std::move(rockfall.carveEdit));
            for (auto& boulder : rockfall.detachedBoulders) {
                if (system.rockfallBoulders.size() >= maximumActiveRockfallBoulders) {
                    system.rockfallBoulders.erase(system.rockfallBoulders.begin());
                }
                system.rockfallBoulders.push_back(std::move(boulder));
            }
            registerVolumetricPlumeTrack(system, wave.eventIdentifier ^ 0x40C6D057ULL, system.currentTimestamp,
                                         rockfall.dustPlume);
            outcome.seismicLedgerChanged = true;
        }
    }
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
    const double peakAcceleration = std::max(2.5, 0.45 * std::pow(10.0, 0.35 * (waveEvent.momentMagnitude - 3.0)));
    const double dynamicStress =
        waveEvent.crustDensityKilogramsPerCubicMeter * waveEvent.shearWaveSpeedMetersPerSecond * 0.45;
    triggerNearFieldFissureAndRockfallForWave(
        system, system.activeWaves.back(), snapshot, relief, observerDirectionUnit, peakAcceleration, dynamicStress,
        atmosphericPressureScale, allowGroundFissure, allowNewmarkRockfall, mutableLedger, outcome);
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
    std::erase_if(system.activeWaves, [&](const SeismicWaveEvent& wave) noexcept {
        return surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, wave.originTimestamp) >
               wave.maximumPropagationLifetimeSeconds;
    });

    system.latestObserverGroundMotion = evaluateSuperposedSeismicGroundMotion(
        system.activeWaves, system.currentTimestamp, explorer, system.planetRadiusMeters);

    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    for (auto& wave : system.activeWaves) {
        if (wave.triggeredNearFieldEffects) {
            continue;
        }
        const SeismicGroundMotionSample local = evaluateSingleSeismicWaveMotion(
            wave, system.currentTimestamp, observerDirection, explorer.east, explorer.up, explorer.south);
        if (local.peakGroundAccelerationMetersPerSecondSquared >= 0.45) {
            const bool allowFissure = wave.sourceKind == SeismicEventSourceKind::TectonicFaultRupture;
            triggerNearFieldFissureAndRockfallForWave(
                system, wave, snapshot, relief, observerDirection, local.peakGroundAccelerationMetersPerSecondSquared,
                local.dynamicShearStressPascals, atmosphericPressureScale, allowFissure, true, mutableLedger, outcome);
        }
    }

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
