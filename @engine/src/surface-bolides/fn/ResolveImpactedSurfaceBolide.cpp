#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::engine::surfaceBolides::detail {
namespace {

[[nodiscard]] std::uint32_t resolveImpactHostCellIndex(const surfaceExplorer::SurfaceRelief& relief,
                                                       const glm::dvec3& directionUnit) noexcept {
    if (relief.planetaryCells && relief.planetaryCells->grid && relief.planetaryCells->grid->totalCellCount > 0U) {
        return world::voronoiSphere::locateVoronoiCell(*relief.planetaryCells->grid,
                                                       {directionUnit.x, directionUnit.y, directionUnit.z});
    }
    return 0U;
}

} // namespace

std::optional<std::string> resolveImpactedSurfaceBolideEvent(
    LiveSurfaceBolideSystem& system, ActiveIncomingBolide& bolide, const glm::dvec3& normalizedObserver,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    surfaceExplorer::SurfaceRelief& effectiveRelief, LiveBolideStepMutationState& mutationState,
    LiveSurfaceBolideStepOutcome& outcome, std::optional<std::vector<ActiveBallisticEjectaVoxel>>& prePruneEjectaBackup,
    std::vector<ActiveBallisticEjectaVoxel>& newlyLandedLiquidMeteorites) {
    const double surfaceDistanceMeters = computeSurfaceDistanceMeters(
        normalizedObserver, bolide.forecast.impactDirectionUnit, system.planetRadiusMeters);
    const auto nonBlockingOptions = makeNonBlockingHorizonSamplingOptions(surfaceDistanceMeters);
    const regionalCrustCascade::RegionalCascadeSamplingOptions* samplingOptions =
        bolide.usesAuthoritativeRelief ? nullptr : &nonBlockingOptions;
    const glm::dvec3 impactDirection{bolide.forecast.impactDirectionUnit.coordinateX,
                                     bolide.forecast.impactDirectionUnit.coordinateY,
                                     bolide.forecast.impactDirectionUnit.coordinateZ};
    const std::uint32_t hostCellIndex = resolveImpactHostCellIndex(effectiveRelief, impactDirection);
    const simulation::time::ExactSeconds exactImpactTimeSeconds = bolide.forecast.impactTimestamp.toExactSeconds();
    ++mutationState.bolideEventSequence;

    const simulation::history::CarrierReference impactSurfaceTileCarrier =
        surfaceFlowPatch::makeSurfaceTileCarrierReference(impactDirection, system.planetRadiusMeters, hostCellIndex,
                                                          bolide.forecast.projectileSpeciesKey);
    simulation::history::CarrierReference bolideEntryCarrier = impactSurfaceTileCarrier;
    bolideEntryCarrier.carrierKind = simulation::history::CarrierKind::BolideBody;

    const std::size_t bolideEntryBatchIndex = outcome.pendingHistoryEvents.entries.size();
    outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
        .record =
            simulation::history::HistoryEventRecord{
                .domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
                .eventKind = simulation::history::HistoryEventKind::BolideEntry,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = system.sourceRunIdentity,
                        .exactTimeSeconds = exactImpactTimeSeconds,
                        .clockModeIdentifier = 1U,
                        .phaseIdentifier = 1U,
                        .substepIndex = mutationState.bolideEventSequence,
                    },
                .carrier = bolideEntryCarrier,
                .primaryQuantity = bolide.forecast.projectileMassKilograms,
                .secondaryQuantity = bolide.forecast.kineticEnergyJoules,
            },
        .localCauseIndex = simulation::history::noLocalCauseEventIndex,
        .stableLocalKey = bolide.forecast.eventIdentifier,
        .mandatory = true,
    });

    std::uint32_t sampleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(effectiveRelief, impactDirection,
                                                                            sampleHint, nullptr, samplingOptions);
    const double ambientKelvin = surfaceSample.surfaceTemperatureKelvin > 0.0f
                                     ? static_cast<double>(surfaceSample.surfaceTemperatureKelvin)
                                     : defaultTarget.surfaceSkinTemperatureKelvin;
    const double localMobileFluidDepthMeters =
        effectiveRelief.localFlow
            ? surfaceExplorer::sampleLocalSurfaceFlowMobileDepthMeters(*effectiveRelief.localFlow, impactDirection)
            : 0.0;
    const bool airburstOccurred = bolide.forecast.airburstOccurred;
    const bool hitMobileLiquidSurface =
        !airburstOccurred && ((localMobileFluidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
                              !bolide.forecast.hitsSolidCrust);
    const bool brakedSubHypervelocityFall = !airburstOccurred && bolide.forecast.atmosphericEntryEvaluated &&
                                            bolide.forecast.surfaceImpactSpeedMetersPerSecond <
                                                simulation::crustalImpacts::minimumCrateringSurfaceSpeedMetersPerSecond;
    const bool nonCrateringSolidFall = !airburstOccurred && bolide.forecast.hitsSolidCrust &&
                                       !(bolide.forecast.predictedCrater.rimRadiusMeters > 0.0f);

    const double authoritativeSurfaceKineticEnergy =
        bolide.forecast.atmosphericEntryEvaluated ? std::max(bolide.forecast.surfaceDeliveredKineticEnergyJoules, 0.0)
                                                  : (bolide.forecast.surfaceDeliveredKineticEnergyJoules > 0.0
                                                         ? bolide.forecast.surfaceDeliveredKineticEnergyJoules
                                                         : bolide.forecast.kineticEnergyJoules);
    LiveBolideImpactEventRecord impactRecord{
        .forecast = bolide.forecast,
        .impactGroundWorldPositionMeters = bolide.impactGroundWorldPositionMeters,
        .ambientTemperatureKelvin = ambientKelvin,
        .peakShockTemperatureKelvin = bolide.forecast.predictedPeakShockFloorTemperatureKelvin,
        .shockThermalEnergyJoules =
            (airburstOccurred || bolide.forecast.atmosphericEntryEvaluated)
                ? std::max(bolide.forecast.predictedShockThermalEnergyJoules, 0.0)
                : (bolide.forecast.predictedShockThermalEnergyJoules > 0.0
                       ? bolide.forecast.predictedShockThermalEnergyJoules
                       : (0.35 * authoritativeSurfaceKineticEnergy *
                          (0.40 + 0.60 * std::clamp(std::sin(bolide.forecast.impactAngleRadians), 0.001, 1.0)))),
        .localMobileFluidDepthMeters = localMobileFluidDepthMeters,
        .targetMatteAlbedoRgb = surfaceSample.matteAlbedoRgb,
        .hitMobileLiquidSurface = hitMobileLiquidSurface,
    };

    const std::size_t impactEventRecordIndex = outcome.newlyImpactedEvents.size();
    outcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
        .targetKind = LiveBolideHistoryBindingTargetKind::ImpactEventRecord,
        .batchEntryIndex = bolideEntryBatchIndex,
        .targetIndex = impactEventRecordIndex,
    });

    CommittedBolideCraterHandle craterHandle{};
    if (!airburstOccurred && !hitMobileLiquidSurface && bolide.forecast.hitsSolidCrust &&
        bolide.forecast.predictedCrater.rimRadiusMeters > 0.0f) {
        auto committedCrater = commitBolideImpactCraterEdit(
            system, bolide, ambientKelvin, speciesCatalog, impactSurfaceTileCarrier, bolideEntryBatchIndex,
            impactEventRecordIndex, effectiveRelief, mutationState, outcome, impactRecord);
        if (!committedCrater) {
            return committedCrater.error();
        }
        craterHandle = *committedCrater;
    }
    outcome.newlyImpactedEvents.push_back(std::move(impactRecord));

    if (airburstOccurred) {
        return std::nullopt;
    }
    if (hitMobileLiquidSurface) {
        if (brakedSubHypervelocityFall || nonCrateringSolidFall) {
            auto survivingMeteoriteBoulders = buildSurvivingMeteoriteDepositedBoulders(
                bolide, system.planetRadiusMeters, ambientKelvin, speciesCatalog, bolideEntryBatchIndex);
            for (auto& meteoriteBoulder : survivingMeteoriteBoulders) {
                meteoriteBoulder.pendingLiquidAbsorption = true;
                meteoriteBoulder.settled = false;
                newlyLandedLiquidMeteorites.push_back(std::move(meteoriteBoulder));
            }
        }
        return std::nullopt;
    }
    if (brakedSubHypervelocityFall || nonCrateringSolidFall) {
        const auto survivingMeteoriteBoulders = buildSurvivingMeteoriteDepositedBoulders(
            bolide, system.planetRadiusMeters, ambientKelvin, speciesCatalog, bolideEntryBatchIndex);
        for (const ActiveBallisticEjectaVoxel& meteoriteBoulder : survivingMeteoriteBoulders) {
            if (auto depositError = commitBolideDepositedEjectaVoxel(system, mutationState, outcome, meteoriteBoulder);
                depositError) {
                return depositError;
            }
        }
        return std::nullopt;
    }

    surfaceExplorer::SurfaceRelief postExcavationRelief = effectiveRelief;
    if (effectiveRelief.liveBolideCraters) {
        auto finishedLedger = std::make_shared<LiveBolideCraterLedger>(*effectiveRelief.liveBolideCraters);
        finishedLedger->currentTimestamp =
            advanceBolideTimestamp(system.currentTimestamp, craterExcavationMaximumDurationSeconds + 1.0);
        postExcavationRelief.liveBolideCraters = std::move(finishedLedger);
    }
    if (!prePruneEjectaBackup.has_value() && system.ejectaVoxels.size() + maximumSingleImpactBallisticEjectaSpawnCount >
                                                 maximumActiveBallisticEjectaVoxels) {
        prePruneEjectaBackup = system.ejectaVoxels;
    }
    std::vector<ActiveBallisticEjectaVoxel> prunedEjecta;
    const BallisticEjectaSpawnResult spawnResult = spawnBallisticEjectaVoxels(
        system.planetSeed, bolide.forecast, bolide.forecast.impactTimestamp, bolide.impactGroundWorldPositionMeters,
        system.planetRadiusMeters, system.surfaceGravityMetersPerSecondSquared, ambientKelvin,
        surfaceSample.matteAlbedoRgb, speciesCatalog, postExcavationRelief, system.ejectaVoxels, samplingOptions,
        &prunedEjecta);
    for (const ActiveBallisticEjectaVoxel& prunedVoxel : prunedEjecta) {
        if (auto depositError = commitBolideDepositedEjectaVoxel(system, mutationState, outcome, prunedVoxel);
            depositError) {
            return depositError;
        }
    }
    const std::size_t ejectaLocalCauseBatchIndex =
        craterHandle.craterBatchIndex != simulation::history::noLocalCauseEventIndex ? craterHandle.craterBatchIndex
                                                                                     : bolideEntryBatchIndex;
    const std::size_t firstSpawnedIndex = spawnResult.firstSpawnedIndex;
    const std::size_t spawnedEndIndex =
        std::min(firstSpawnedIndex + spawnResult.spawnedCount, system.ejectaVoxels.size());
    for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < spawnedEndIndex; ++ejectaIndex) {
        system.ejectaVoxels[ejectaIndex].pendingLocalCauseBatchIndex = ejectaLocalCauseBatchIndex;
    }
    if (craterHandle.craterLedgerIndex.has_value()) {
        conserveCraterAndDiscreteEjectaVolume(system, bolide, firstSpawnedIndex, spawnedEndIndex,
                                              *craterHandle.craterLedgerIndex, mutationState, outcome);
    }
    return std::nullopt;
}

} // namespace derivean::engine::surfaceBolides::detail
