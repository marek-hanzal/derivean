#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet/fn/CoupleSeismicSurfaceFlow.hpp"
#include "planet/service/PlanetControl.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include <algorithm>
#include <glm/geometric.hpp>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

using namespace engine::seismicMechanics;

} // namespace

PlanetControl::Result PlanetControl::coupleBolideImpactsToSeismicsAndFlow(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceBolides::LiveSurfaceBolideStepOutcome& outcome) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || !surface.relief) {
        return {};
    }
    if (!liveHazards_.liveSeismicSystem) {
        synchronizeLiveSeismicState(snapshot);
    }
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravity = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);

    bool flowMutated = false;
    std::vector<engine::surfaceFlowPatch::LocalSurfaceFlowPatch*> residentPatches;
    if (surfaceFlow_.store) {
        residentPatches = collectResidentSurfaceFlowPatches(*surfaceFlow_.store);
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
                sampleLocalCrustalElasticProperties(&snapshot, surface.relief.get(), impactUnit);
            SeismicWaveEvent impactWave =
                buildSeismicWaveFromBolideImpact(impactEvent.forecast, elastic, radiusMeters, gravity);
            impactWave.causeHistoryEventIdentifier = impactEvent.bolideHistoryEventIdentifier;
            registerSeismicWaveEvent(*liveHazards_.liveSeismicSystem, impactWave);
        }
        if (!brakedSubHypervelocityFall && !nonCrateringSolidFall) {
            registerVolumetricPlumeTrack(
                *liveHazards_.liveSeismicSystem, impactEvent.forecast.eventIdentifier ^ 0x910AEULL,
                impactEvent.forecast.impactTimestamp,
                buildImpactVolumetricPlumeInstance(impactEvent.forecast, impactEvent.impactGroundWorldPositionMeters,
                                                   impactEvent.targetMatteAlbedoRgb,
                                                   impactEvent.peakShockTemperatureKelvin, gravity,
                                                   atmosphericPressureScale, impactEvent.hitMobileLiquidSurface));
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
        if (liveHazards_.liveBolideSystem) {
            bool fallbackCraterLedgerChanged = false;
            engine::surfaceBolides::LiveSurfaceBolideStepOutcome fallbackOutcome{};
            engine::surfaceBolides::resolveLandedLiquidEjectaHandoff(
                *liveHazards_.liveBolideSystem, outcome.landedIntoLiquidEjecta, absorbedFlags,
                fallbackCraterLedgerChanged, nullptr, &fallbackOutcome);
            if (auto committed = engine::surfaceBolides::commitLiveSurfaceBolideHistoryBatch(
                    run_, *liveHazards_.liveBolideSystem, fallbackOutcome);
                !committed) {
                return std::unexpected(std::move(committed.error()));
            }
            if (fallbackCraterLedgerChanged && liveHazards_.liveBolideSystem->craterLedger) {
                surface.relief =
                    attachLiveBolideCraterLedger(surface.relief, liveHazards_.liveBolideSystem->craterLedger);
                if (surfaceSession_.surfaceCollision) {
                    surfaceSession_.surfaceCollision->invalidateTerrain();
                }
            }
        }
    }
    if (flowMutated && surfaceFlow_.store) {
        republishActiveSurfaceFlowSnapshot(surface, *surfaceFlow_.store, surfaceFlow_.workQueue.get());
    }
    return {};
}

} // namespace derivean::application
