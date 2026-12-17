#include "planet/service/PlanetControl.hpp"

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
#include <utility>

namespace derivean::application {

using namespace engine::seismicMechanics;
using namespace engine::surfaceExplorer;

void PlanetControl::synchronizeLiveSeismicState(const engine::planetRun::Snapshot& snapshot) {
    if (!surface_.active || !snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields) {
        return;
    }
    if (!liveSeismicSystem_) {
        liveSeismicSystem_ = std::make_unique<LiveSeismicSystem>();
    }
    const auto status = read();
    const std::uint64_t planetSeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : status.configuration.seed;
    const std::uint64_t matterRevision = snapshot.sample->matter->fields->revision;
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    synchronizeLiveSeismicSystem(*liveSeismicSystem_, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
                                 resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot),
                                 computeEffectiveBolideTimestamp(snapshot));
    if (surface_.relief && liveSeismicSystem_->seismicLedger) {
        surface_.relief = attachLiveSeismicLedger(surface_.relief, liveSeismicSystem_->seismicLedger);
    }
}

void PlanetControl::coupleBolideImpactsToSeismicsAndFlow(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceBolides::LiveSurfaceBolideStepOutcome& outcome) {
    if (!surface_.active || !surface_.relief) {
        return;
    }
    if (!liveSeismicSystem_) {
        synchronizeLiveSeismicState(snapshot);
    }
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravity = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double atmosphericPressureScale =
        cachedSurfaceMap_ ? cachedSurfaceMap_->surfaceAtmosphericPressureScale : 0.0;

    bool flowMutated = false;
    std::vector<engine::surfaceFlowPatch::LocalSurfaceFlowPatch*> residentPatches;
    if (surfaceFlowStore_) {
        residentPatches = collectResidentSurfaceFlowPatches(*surfaceFlowStore_);
    }
    for (const auto& impactEvent : outcome.newlyImpactedEvents) {
        const glm::dvec3 impactUnit = glm::normalize(glm::dvec3{impactEvent.forecast.impactDirectionUnit.coordinateX,
                                                                impactEvent.forecast.impactDirectionUnit.coordinateY,
                                                                impactEvent.forecast.impactDirectionUnit.coordinateZ});
        const LocalCrustalElasticProperties elastic =
            sampleLocalCrustalElasticProperties(&snapshot, surface_.relief.get(), impactUnit);
        registerSeismicWaveEvent(*liveSeismicSystem_, buildSeismicWaveFromBolideImpact(impactEvent.forecast, elastic,
                                                                                       radiusMeters, gravity));
        registerVolumetricPlumeTrack(
            *liveSeismicSystem_, impactEvent.forecast.eventIdentifier ^ 0x910AEULL,
            impactEvent.forecast.impactTimestamp,
            buildImpactVolumetricPlumeInstance(impactEvent.forecast, impactEvent.impactGroundWorldPositionMeters,
                                               impactEvent.targetMatteAlbedoRgb, impactEvent.peakShockTemperatureKelvin,
                                               gravity, atmosphericPressureScale, impactEvent.hitMobileLiquidSurface));
        if (impactEvent.hitMobileLiquidSurface && !residentPatches.empty()) {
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
            engine::surfaceBolides::resolveLandedLiquidEjectaHandoff(*liveBolideSystem_, outcome.landedIntoLiquidEjecta,
                                                                     absorbedFlags, fallbackCraterLedgerChanged);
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
}

void PlanetControl::advanceLiveSeismicStateForStep(const engine::planetRun::Snapshot& snapshot, double deltaSeconds,
                                                   bool& seismicTerrainChangedOut) {
    seismicTerrainChangedOut = false;
    if (!surface_.active || !surface_.relief || !(deltaSeconds > 0.0)) {
        return;
    }
    if (!liveSeismicSystem_) {
        synchronizeLiveSeismicState(snapshot);
    }
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double atmosphericPressureScale =
        cachedSurfaceMap_ ? cachedSurfaceMap_->surfaceAtmosphericPressureScale : 0.0;
    const auto outcome =
        advanceLiveSeismicSystem(*liveSeismicSystem_, computeEffectiveBolideTimestamp(snapshot), &snapshot,
                                 *surface_.relief, surface_.explorer, atmosphericPressureScale);
    applySeismicOutcomeToSurfaceAndFlow(surface_, liveSeismicSystem_->seismicLedger, outcome, radiusMeters,
                                        surfaceCollision_.get(), surfaceFlowStore_.get(), surfaceFlowWorkQueue_.get(),
                                        seismicTerrainChangedOut);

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
}

PlanetControl::Result PlanetControl::watchNextUpcomingBolide() {
    const auto status = read();
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter) {
        return std::unexpected("No planet available.");
    }
    refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
    if (!cachedUpcomingBolide_) {
        return std::unexpected("No upcoming bolide impact within the forecast search window.");
    }
    return watchUpcomingBolideImpact(*cachedUpcomingBolide_);
}

PlanetControl::Result PlanetControl::triggerLocalSeismicEvent(double momentMagnitude, double strikeAzimuthRadians,
                                                              bool allowGroundFissure, bool allowNewmarkRockfall) {
    if (!surface_.active || !surface_.relief) {
        return std::unexpected("Enter 3D surface mode before triggering a local seismic event.");
    }
    if (!std::isfinite(momentMagnitude) || momentMagnitude < 2.0 || momentMagnitude > 8.5 ||
        !std::isfinite(strikeAzimuthRadians)) {
        return std::unexpected("Seismic moment magnitude must be in [2.0, 8.5] with finite strike azimuth.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto& snapshot = *status.snapshot;
    synchronizeLiveSeismicState(snapshot);
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const glm::dvec3 observerUnit = surfaceGroundDirection(surface_.explorer, radiusMeters);
    const glm::dvec3 strikeUnit = glm::normalize(surface_.explorer.east * std::cos(strikeAzimuthRadians) +
                                                 surface_.explorer.south * std::sin(strikeAzimuthRadians));
    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(&snapshot, surface_.relief.get(), observerUnit);
    const std::uint64_t eventIdentifier =
        (liveSeismicSystem_->planetSeed ^ (liveSeismicSystem_->visualRevision + 1U) * 0x9E3779B97F4A7C15ULL) | 1ULL;
    const SeismicWaveEvent wave =
        buildTectonicSeismicWaveEvent(eventIdentifier, liveSeismicSystem_->currentTimestamp, observerUnit, strikeUnit,
                                      momentMagnitude, 800.0, elastic, radiusMeters);
    const double atmosphericPressureScale =
        cachedSurfaceMap_ ? cachedSurfaceMap_->surfaceAtmosphericPressureScale : 0.0;
    const auto outcome =
        injectPhysicalNearFieldSeismicEvent(*liveSeismicSystem_, wave, &snapshot, *surface_.relief, observerUnit,
                                            atmosphericPressureScale, allowGroundFissure, allowNewmarkRockfall);
    bool terrainChanged = false;
    applySeismicOutcomeToSurfaceAndFlow(surface_, liveSeismicSystem_->seismicLedger, outcome, radiusMeters,
                                        surfaceCollision_.get(), surfaceFlowStore_.get(), surfaceFlowWorkQueue_.get(),
                                        terrainChanged);
    refreshSurfaceDynamicBolidePresentation(snapshot);
    refreshSurfaceGroundReadings(surface_, radiusMeters);
    surface_.surfaceRevision = ++surfaceRevision_;
    prepared_.reset();
    return {};
}

} // namespace derivean::application
