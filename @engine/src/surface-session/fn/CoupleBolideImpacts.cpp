#include "surface-session/fn/CoupleSurfaceHazards.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceSession {

void coupleBolideImpactsToSeismicsAndFlow(const planetRun::Snapshot& snapshot,
                                          const surfaceBolides::LiveSurfaceBolideStepOutcome& outcome,
                                          const SurfaceSessionCouplingTarget& target,
                                          surfaceBolides::LiveSurfaceBolideSystem* liveBolideSystem,
                                          seismicMechanics::LiveSeismicSystem& liveSeismicSystem,
                                          surfaceBolides::LiveSurfaceBolideStepOutcome& fallbackBolideOutcomeOut,
                                          bool& fallbackCraterLedgerChangedOut) {
    fallbackCraterLedgerChangedOut = false;
    if (target.relief == nullptr || !(*target.relief)) {
        return;
    }
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravity = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);

    bool flowMutated = false;
    std::vector<surfaceFlowPatch::LocalSurfaceFlowPatch*> residentPatches;
    if (target.surfaceFlowStore != nullptr) {
        residentPatches = collectResidentSurfaceFlowPatches(*target.surfaceFlowStore);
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
            const seismicMechanics::LocalCrustalElasticProperties elastic =
                seismicMechanics::sampleLocalCrustalElasticProperties(&snapshot, target.relief->get(), impactUnit);
            seismicMechanics::SeismicWaveEvent impactWave = seismicMechanics::buildSeismicWaveFromBolideImpact(
                impactEvent.forecast, elastic, radiusMeters, gravity);
            impactWave.causeHistoryEventIdentifier = impactEvent.bolideHistoryEventIdentifier;
            seismicMechanics::registerSeismicWaveEvent(liveSeismicSystem, impactWave);
        }
        if (!brakedSubHypervelocityFall && !nonCrateringSolidFall) {
            seismicMechanics::registerVolumetricPlumeTrack(
                liveSeismicSystem, impactEvent.forecast.eventIdentifier ^ 0x910AEULL,
                impactEvent.forecast.impactTimestamp,
                seismicMechanics::buildImpactVolumetricPlumeInstance(
                    impactEvent.forecast, impactEvent.impactGroundWorldPositionMeters, impactEvent.targetMatteAlbedoRgb,
                    impactEvent.peakShockTemperatureKelvin, gravity, atmosphericPressureScale,
                    impactEvent.hitMobileLiquidSurface));
        }
        if (impactEvent.hitMobileLiquidSurface && !brakedSubHypervelocityFall && !nonCrateringSolidFall &&
            !residentPatches.empty()) {
            flowMutated |=
                surfaceFlowPatch::injectBolideSplashWaveAcrossSurfaceFlowPatches(residentPatches, impactEvent);
        }
    }
    if (!outcome.landedIntoLiquidEjecta.empty()) {
        std::vector<std::uint8_t> absorbedFlags(outcome.landedIntoLiquidEjecta.size(), 0U);
        for (std::size_t packetIndex = 0U; packetIndex < outcome.landedIntoLiquidEjecta.size(); ++packetIndex) {
            const auto& packet = outcome.landedIntoLiquidEjecta[packetIndex];
            for (auto* patch : residentPatches) {
                if (surfaceFlowPatch::absorbLandedEjectaIntoSurfaceFlowPatch(*patch, packet)) {
                    absorbedFlags[packetIndex] = 1U;
                    flowMutated = true;
                    break;
                }
            }
        }
        if (liveBolideSystem != nullptr) {
            surfaceBolides::resolveLandedLiquidEjectaHandoff(*liveBolideSystem, outcome.landedIntoLiquidEjecta,
                                                             absorbedFlags, fallbackCraterLedgerChangedOut, nullptr,
                                                             &fallbackBolideOutcomeOut);
        }
    }
    if (flowMutated && target.surfaceFlowStore != nullptr) {
        republishActiveSurfaceFlowSnapshot(target);
    }
}

} // namespace derivean::engine::surfaceSession
