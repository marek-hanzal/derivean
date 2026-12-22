#include "planet/service/PlanetControl.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet/fn/CoupleSeismicSurfaceFlow.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::application {

using namespace engine::seismicMechanics;
using namespace engine::surfaceExplorer;

void PlanetControl::synchronizeLiveSeismicState(const engine::planetRun::Snapshot& snapshot) {
    if (!surface_.active || snapshot.columns() == nullptr) {
        return;
    }
    if (!liveSeismicSystem_) {
        liveSeismicSystem_ = std::make_unique<LiveSeismicSystem>();
    }
    const auto status = read();
    const std::uint64_t planetSeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : status.configuration.seed;
    const std::uint64_t matterRevision = snapshot.revision();
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const auto effectiveTimestamp = computeEffectiveBolideTimestamp(snapshot);
    LiveSeismicStepOutcome settledOutcome{};
    synchronizeLiveSeismicSystem(*liveSeismicSystem_, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
                                 resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot), effectiveTimestamp,
                                 &settledOutcome);
    if (!settledOutcome.pendingHistoryEvents.empty()) {
        static_cast<void>(commitLiveSeismicHistoryBatch(run_, *liveSeismicSystem_, settledOutcome));
    }
    if (settledOutcome.seismicLedgerChanged || !settledOutcome.landedIntoLiquidRockfallBoulders.empty()) {
        bool settledTerrainChanged = false;
        LiveSeismicStepOutcome settledFallbackOutcome{};
        applySeismicOutcomeToSurfaceAndFlow(
            surface_, liveSeismicSystem_.get(), settledOutcome, radiusMeters, surfaceCollision_.get(),
            surfaceFlowStore_.get(), surfaceFlowWorkQueue_.get(), settledTerrainChanged, &settledFallbackOutcome);
        if (!settledFallbackOutcome.pendingHistoryEvents.empty()) {
            static_cast<void>(commitLiveSeismicHistoryBatch(run_, *liveSeismicSystem_, settledFallbackOutcome));
        }
    }
    if (surface_.relief) {
        const glm::dvec3 observerUnit = surfaceGroundDirection(surface_.explorer, radiusMeters);
        const double distanceFromLastCatchUpMeters =
            liveSeismicSystem_->hasCaughtUpRegion
                ? (radiusMeters *
                   std::acos(std::clamp(glm::dot(observerUnit, liveSeismicSystem_->lastCatchUpRegionDirectionUnit),
                                        -1.0, 1.0)))
                : std::numeric_limits<double>::infinity();
        if (!liveSeismicSystem_->hasCaughtUpRegion || distanceFromLastCatchUpMeters > 25'000.0) {
            const auto historyStart =
                engine::surfaceBolides::makeBolideTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds, 0.0);
            const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
            auto catchUpOutcome =
                catchUpLiveSeismicHistoryAtRegion(*liveSeismicSystem_, historyStart, effectiveTimestamp, &snapshot,
                                                  *surface_.relief, observerUnit, atmosphericPressureScale);
            if (commitLiveSeismicHistoryBatch(run_, *liveSeismicSystem_, catchUpOutcome).has_value()) {
                bool seismicTerrainChanged = false;
                LiveSeismicStepOutcome catchUpFallbackOutcome{};
                applySeismicOutcomeToSurfaceAndFlow(surface_, liveSeismicSystem_.get(), catchUpOutcome, radiusMeters,
                                                    surfaceCollision_.get(), surfaceFlowStore_.get(),
                                                    surfaceFlowWorkQueue_.get(), seismicTerrainChanged,
                                                    &catchUpFallbackOutcome);
                if (!catchUpFallbackOutcome.pendingHistoryEvents.empty()) {
                    static_cast<void>(commitLiveSeismicHistoryBatch(run_, *liveSeismicSystem_, catchUpFallbackOutcome));
                }
            }
        }
        const auto faultForecast = findNearestActiveFaultAndNaturalQuakeForecast(
            &snapshot, surface_.relief.get(), planetSeed, radiusMeters, observerUnit, effectiveTimestamp, 3'600.0);
        if (faultForecast.foundActiveFault) {
            surface_.nearestActiveFault = faultForecast;
        } else {
            surface_.nearestActiveFault.reset();
        }
        if (liveSeismicSystem_->seismicLedger) {
            surface_.relief = attachLiveSeismicLedger(surface_.relief, liveSeismicSystem_->seismicLedger);
        }
    }
}

PlanetControl::Result PlanetControl::coupleBolideImpactsToSeismicsAndFlow(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceBolides::LiveSurfaceBolideStepOutcome& outcome) {
    if (!surface_.active || !surface_.relief) {
        return {};
    }
    if (!liveSeismicSystem_) {
        synchronizeLiveSeismicState(snapshot);
    }
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravity = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);

    bool flowMutated = false;
    std::vector<engine::surfaceFlowPatch::LocalSurfaceFlowPatch*> residentPatches;
    if (surfaceFlowStore_) {
        residentPatches = collectResidentSurfaceFlowPatches(*surfaceFlowStore_);
    }
    for (const auto& impactEvent : outcome.newlyImpactedEvents) {
        if (impactEvent.forecast.airburstOccurred) {
            continue;
        }
        const bool brakedSubHypervelocityFall =
            impactEvent.forecast.atmosphericEntryEvaluated &&
            impactEvent.forecast.surfaceImpactSpeedMetersPerSecond <
                simulation::crustalImpacts::minimumCrateringSurfaceSpeedMetersPerSecond;
        const bool nonCrateringSolidFall =
            impactEvent.forecast.hitsSolidCrust && !(impactEvent.forecast.predictedCrater.rimRadiusMeters > 0.0f);
        const bool hasSignificantSeismicEnergy = !impactEvent.forecast.atmosphericEntryEvaluated ||
                                                 impactEvent.forecast.predictedSeismicRadiatedEnergyJoules > 1.0;
        if (hasSignificantSeismicEnergy) {
            const glm::dvec3 impactUnit =
                glm::normalize(glm::dvec3{impactEvent.forecast.impactDirectionUnit.coordinateX,
                                          impactEvent.forecast.impactDirectionUnit.coordinateY,
                                          impactEvent.forecast.impactDirectionUnit.coordinateZ});
            const LocalCrustalElasticProperties elastic =
                sampleLocalCrustalElasticProperties(&snapshot, surface_.relief.get(), impactUnit);
            SeismicWaveEvent impactWave =
                buildSeismicWaveFromBolideImpact(impactEvent.forecast, elastic, radiusMeters, gravity);
            impactWave.causeHistoryEventIdentifier = impactEvent.bolideHistoryEventIdentifier;
            registerSeismicWaveEvent(*liveSeismicSystem_, impactWave);
        }
        if (!brakedSubHypervelocityFall && !nonCrateringSolidFall) {
            registerVolumetricPlumeTrack(*liveSeismicSystem_, impactEvent.forecast.eventIdentifier ^ 0x910AEULL,
                                         impactEvent.forecast.impactTimestamp,
                                         buildImpactVolumetricPlumeInstance(
                                             impactEvent.forecast, impactEvent.impactGroundWorldPositionMeters,
                                             impactEvent.targetMatteAlbedoRgb, impactEvent.peakShockTemperatureKelvin,
                                             gravity, atmosphericPressureScale, impactEvent.hitMobileLiquidSurface));
        }
        if (impactEvent.hitMobileLiquidSurface && !brakedSubHypervelocityFall && !nonCrateringSolidFall &&
            !residentPatches.empty()) {
            flowMutated |=
                engine::surfaceFlowPatch::injectBolideSplashWaveAcrossSurfaceFlowPatches(residentPatches, impactEvent);
        }
    }
    if (!outcome.landedIntoLiquidEjecta.empty()) {
        std::vector<std::uint8_t> absorbedFlags(outcome.landedIntoLiquidEjecta.size(), 0U);
        for (std::size_t packetIndex = 0U; packetIndex < outcome.landedIntoLiquidEjecta.size(); ++packetIndex) {
            const auto& packet = outcome.landedIntoLiquidEjecta[packetIndex];
            for (auto* patch : residentPatches) {
                if (engine::surfaceFlowPatch::absorbLandedEjectaIntoSurfaceFlowPatch(*patch, packet)) {
                    absorbedFlags[packetIndex] = 1U;
                    flowMutated = true;
                    break;
                }
            }
        }
        if (liveBolideSystem_) {
            bool fallbackCraterLedgerChanged = false;
            engine::surfaceBolides::LiveSurfaceBolideStepOutcome fallbackOutcome{};
            engine::surfaceBolides::resolveLandedLiquidEjectaHandoff(*liveBolideSystem_, outcome.landedIntoLiquidEjecta,
                                                                     absorbedFlags, fallbackCraterLedgerChanged,
                                                                     nullptr, &fallbackOutcome);
            if (auto committed = engine::surfaceBolides::commitLiveSurfaceBolideHistoryBatch(run_, *liveBolideSystem_,
                                                                                             fallbackOutcome);
                !committed) {
                return std::unexpected(std::move(committed.error()));
            }
            if (fallbackCraterLedgerChanged && liveBolideSystem_->craterLedger) {
                surface_.relief = attachLiveBolideCraterLedger(surface_.relief, liveBolideSystem_->craterLedger);
                if (surfaceCollision_) {
                    surfaceCollision_->invalidateTerrain();
                }
            }
        }
    }
    if (flowMutated && surfaceFlowStore_) {
        republishActiveSurfaceFlowSnapshot(surface_, *surfaceFlowStore_, surfaceFlowWorkQueue_.get());
    }
    return {};
}

PlanetControl::Result PlanetControl::advanceLiveSeismicStateForStep(const engine::planetRun::Snapshot& snapshot,
                                                                    double deltaSeconds,
                                                                    bool& seismicTerrainChangedOut) {
    seismicTerrainChangedOut = false;
    if (!surface_.active || !surface_.relief || !(deltaSeconds > 0.0)) {
        return {};
    }
    if (!liveSeismicSystem_) {
        synchronizeLiveSeismicState(snapshot);
    }
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
    auto outcome = advanceLiveSeismicSystem(*liveSeismicSystem_, computeEffectiveBolideTimestamp(snapshot), &snapshot,
                                            *surface_.relief, surface_.explorer, atmosphericPressureScale);
    if (auto committed = commitLiveSeismicHistoryBatch(run_, *liveSeismicSystem_, outcome); !committed) {
        return std::unexpected(std::move(committed.error()));
    }
    LiveSeismicStepOutcome fallbackOutcome{};
    applySeismicOutcomeToSurfaceAndFlow(surface_, liveSeismicSystem_.get(), outcome, radiusMeters,
                                        surfaceCollision_.get(), surfaceFlowStore_.get(), surfaceFlowWorkQueue_.get(),
                                        seismicTerrainChangedOut, &fallbackOutcome);
    if (!fallbackOutcome.pendingHistoryEvents.empty()) {
        if (auto committedFallback = commitLiveSeismicHistoryBatch(run_, *liveSeismicSystem_, fallbackOutcome);
            !committedFallback) {
            return std::unexpected(std::move(committedFallback.error()));
        }
    }

    const auto& motion = liveSeismicSystem_->latestObserverGroundMotion;
    const double altitudeAttenuation =
        surface_.explorer.flying ? std::exp(-std::max(surface_.explorer.altitudeMeters, 0.0) / 18.0) : 1.0;
    surface_.seismicCameraDisplacementChartMeters = motion.displacementChartMeters * altitudeAttenuation;
    if (!surface_.explorer.flying && surface_.explorer.grounded &&
        motion.peakGroundAccelerationMetersPerSecondSquared > 0.15) {
        const double impulseStepSeconds = std::min(deltaSeconds, 0.05);
        surface_.explorer.horizontalVelocityMetersPerSecond +=
            glm::dvec2{motion.accelerationChartMetersPerSecondSquared.x,
                       motion.accelerationChartMetersPerSecondSquared.z} *
            (0.35 * impulseStepSeconds);
        const double verticalLift =
            motion.accelerationChartMetersPerSecondSquared.y - surface_.localGravityMetersPerSecondSquared;
        if (verticalLift > 0.0) {
            surface_.explorer.radialVelocityMetersPerSecond += verticalLift * impulseStepSeconds;
        }
        seismicTerrainChangedOut = true;
    }
    refreshSurfaceDynamicBolidePresentation(snapshot);
    return {};
}

PlanetControl::Result PlanetControl::watchNextUpcomingBolide() {
    const auto status = read();
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available.");
    }
    refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
    if (!cachedUpcomingBolide_) {
        return std::unexpected("No upcoming bolide impact within the forecast search window.");
    }
    return watchUpcomingBolideImpact(*cachedUpcomingBolide_);
}

} // namespace derivean::application
