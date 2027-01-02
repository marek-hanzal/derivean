// Cohesive root planetary evolution step driver (288 lines): manages recycled in-place buffer advancement, coupled
// multi-substep orchestration, and full-interval conservation closure with atomic rollback on violation.
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "column-atmosphere/schema/VolcanicAtmosphereForcing.hpp"
#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/CopyPlanetColumns.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumnsHelpers.hpp"
#include "planet-evolution/fn/AdvanceSubstepSurfaceEvolution.hpp"
#include "planet-evolution/fn/AdvanceSubstepThermalAndBolides.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"
#include "planet-evolution/fn/ReconcileStepImpactCraters.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"
#include "planet-evolution/schema/PlanetStepScratchWorkspace.hpp"
#include "scratch-memory/fn/ReleaseSimulationScratchMemory.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include <atomic>
#include <cmath>
#include <cstdint>
#include <utility>

namespace derivean::simulation::planetEvolution {
namespace {

std::atomic<bool> hasActiveDeepTimeScratch{false};

} // namespace

std::expected<void, std::string> advancePlanetColumnsInto(const planetColumns::PlanetColumns& committedColumns,
                                                          const time::PhysicalInterval& interval,
                                                          PlanetStepResult& result, const PlanetStepInputs& inputs) {
    auto validatedCommitted = detail::validateCommittedPlanetStepStart(committedColumns, interval, inputs);
    if (!validatedCommitted) {
        return std::unexpected(std::move(validatedCommitted.error()));
    }
    const planetColumns::PlanetColumnBalance committedBalance = *validatedCommitted;
    planetColumns::PlanetColumnBalance substepStartBalance = committedBalance;

    planetColumns::copyPlanetColumnsInto(committedColumns, result.columns, inputs.workQueue);
    result.balance = {};
    result.impacts = {};
    result.mantle = {};
    result.tectonics = {};
    result.fracture = {};
    result.flexure = {};
    result.atmosphere = {};
    result.hydrosphere = {};
    result.biosphere = {};
    result.erosion = {};
    result.aeolian = {};

    constexpr double deepTimeScratchRetentionThresholdSeconds = 86'400.0;
    const double stepDurationSeconds = interval.durationSeconds.toDouble();
    if (stepDurationSeconds <= deepTimeScratchRetentionThresholdSeconds &&
        hasActiveDeepTimeScratch.exchange(false, std::memory_order_acq_rel)) {
        scratchMemory::releaseSimulationScratchMemory(inputs.workQueue);
    } else if (stepDurationSeconds > deepTimeScratchRetentionThresholdSeconds) {
        hasActiveDeepTimeScratch.store(true, std::memory_order_release);
    }

    thread_local scratchMemory::ManagedThreadLocalScratch<detail::PlanetStepScratchWorkspace> scratchHolder{};
    detail::PlanetStepScratchWorkspace& scratch = scratchHolder.get();
    scratch.surfaceResurfacing.cellStepResurfacingFraction.clear();
    scratch.surfaceResurfacing.cellStepEruptiveBurialMeters.clear();
    scratch.newlyCreatedMacroCraters.firstNewMacroCraterIndex = 0U;
    scratch.newlyCreatedMacroCraters.arrivalTimesSeconds.clear();
    time::ExactSeconds substepCursor = interval.beginSeconds;
    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    std::uint32_t executedSubstepCount = 0U;

    while (substepCursor < intervalEnd) {
        // Single fused parallel cooling-regime scan replaces 6 separate serial full-planet scans per substep.
        const detail::PlanetCoolingRegimeSummary startRegime =
            detail::evaluatePlanetCoolingRegimeSummary(result.columns, inputs.workQueue);
        const bool atmospherePathActiveAtStart = startRegime.hasActiveAtmospherePath;
        const time::ExactSeconds substepEnd =
            detail::computeNextCoupledSubstepEndFromSummary(result.columns, startRegime, substepCursor, intervalEnd);
        const time::PhysicalInterval substepInterval{
            .beginSeconds = substepCursor,
            .durationSeconds = substepEnd - substepCursor,
        };
        substepCursor = substepEnd;
        ++executedSubstepCount;

        scratch.newlyCreatedMacroCraters.firstNewMacroCraterIndex = result.columns.impactCraters.macroCraters.size();
        scratch.newlyCreatedMacroCraters.arrivalTimesSeconds.clear();
        const std::uint32_t previousImpactFracturedEdges = result.impacts.newlyFracturedEdgeCount;
        const double substepDurationSeconds = substepInterval.durationSeconds.toDouble();
        constexpr double asthenosphericRelaxationCaptureHorizonSeconds =
            100.0 * columnFlexure::asthenosphericFlexuralRelaxationTimescaleSeconds;
        scratch.bedrockSnapshot.captured = false;
        if (substepDurationSeconds < asthenosphericRelaxationCaptureHorizonSeconds && !startRegime.hasActiveFluidLid) {
            detail::captureQuasiStaticBedrockSnapshotInto(result.columns, inputs.workQueue, scratch.bedrockSnapshot);
        }

        // Pre-generate the substep's deterministic bolide stream ONCE and slice contiguous arrival spans by cursor.
        const auto substepBolides =
            columnImpacts::generateColumnBolideEventsInInterval(result.columns, substepInterval);
        columnClimate::resetStepClimateTransferCache(scratch.stepClimateCache);

        auto deferredSecondThermalHalf = detail::advanceSubstepThermalAndBolides(
            result.columns, substepInterval, substepBolides, atmospherePathActiveAtStart, substepStartBalance, inputs,
            result.impacts, result.atmosphere, scratch.newlyCreatedMacroCraters.arrivalTimesSeconds,
            &scratch.stepClimateCache, &startRegime);
        if (!deferredSecondThermalHalf) {
            return std::unexpected(std::move(deferredSecondThermalHalf.error()));
        }
        planetColumns::refreshColumnCrustalThicknesses(result.columns, inputs.workQueue);
        const std::uint32_t substepImpactFracturedEdges =
            result.impacts.newlyFracturedEdgeCount - previousImpactFracturedEdges;
        const bool canRelaxFromPriorBedrock =
            scratch.bedrockSnapshot.captured && !detail::hasActiveFluidLidSolidification(result.columns);
        const double asthenosphericRetentionDecay =
            canRelaxFromPriorBedrock
                ? std::exp(-substepDurationSeconds / columnFlexure::asthenosphericFlexuralRelaxationTimescaleSeconds)
                : 0.0;
        const double activeBedrockRetentionFactor =
            asthenosphericRetentionDecay > 1.0e-12 ? asthenosphericRetentionDecay : 0.0;
        const QuasiStaticBedrockSnapshot* activeQuasiStaticBedrock =
            activeBedrockRetentionFactor > 0.0 ? &scratch.bedrockSnapshot : nullptr;

        // Engine 2 (Slice 3A): Decoupled 2D spherical upper-mantle poloidal convection, basal traction, and
        // conservative horizontal mantle heat transport.
        auto mantle =
            columnMantle::evolveColumnMantle(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!mantle) {
            return std::unexpected("Column mantle: " + mantle.error());
        }
        detail::accumulateMantleSummary(result.mantle, *mantle);

        // Refresh derived isostatic thicknesses and elevation before unified visco-plastic plate evolution, saving
        // prior flexure across Deep-Time tectonics so pre-surface submarine flexure sees exact unflexed water depths.
        if (activeQuasiStaticBedrock != nullptr) {
            detail::refreshQuasiStaticBedrockElevation(result.columns, *activeQuasiStaticBedrock,
                                                       activeBedrockRetentionFactor, inputs.workQueue);
        } else {
            scratch.priorStepFlexuralDeflectionMeters.assign(result.columns.flexuralDeflectionMeters.begin(),
                                                             result.columns.flexuralDeflectionMeters.end());
            planetColumns::refreshColumnIsostasyPreservingFlexure(result.columns, inputs.workQueue);
        }

        // Engine 3: Unified visco-plastic plate tectonics, damage evolution, crustal transport, and differentiation.
        auto tectonics = columnTectonics::evolveColumnTectonics(result.columns, substepInterval, inputs.cancellation,
                                                                inputs.workQueue, &scratch.surfaceResurfacing,
                                                                activeQuasiStaticBedrock == nullptr);
        if (!tectonics) {
            return std::unexpected("Column tectonics: " + tectonics.error());
        }
        detail::accumulateTectonicsAndFractureSummary(result.tectonics, result.fracture, *tectonics,
                                                      substepImpactFracturedEdges);
        const time::ExactSeconds firstFlexureHalfDuration =
            time::scaleExactSecondsByFraction(substepInterval.durationSeconds, 1U, 2U);
        if (activeQuasiStaticBedrock != nullptr) {
            detail::refreshQuasiStaticBedrockElevation(result.columns, *activeQuasiStaticBedrock,
                                                       activeBedrockRetentionFactor, inputs.workQueue);
        } else {
            result.columns.flexuralDeflectionMeters.assign(scratch.priorStepFlexuralDeflectionMeters.begin(),
                                                           scratch.priorStepFlexuralDeflectionMeters.end());
            planetColumns::refreshColumnIsostasyPreservingFlexure(result.columns, inputs.workQueue);
            const time::PhysicalInterval preSurfaceFlexureInterval{
                .beginSeconds = substepInterval.beginSeconds,
                .durationSeconds = firstFlexureHalfDuration,
            };
            auto preSurfaceFlexure = columnFlexure::evolveColumnFlexure(result.columns, preSurfaceFlexureInterval,
                                                                        inputs.cancellation, inputs.workQueue);
            if (!preSurfaceFlexure) {
                return std::unexpected("Column flexure (pre-surface): " + preSurfaceFlexure.error());
            }
            detail::accumulateFlexureSummary(result.flexure, *preSurfaceFlexure);
        }

        // Engines 4..4d & 3b: Atmosphere, hydrosphere, biosphere redox, surface erosion, and aeolian transport.
        const columnAtmosphere::VolcanicAtmosphereForcing volcanicForcing{
            .ridgeBasaltEmplacedKilograms = tectonics->ridgeBasaltEmplacedKilograms,
            .decompressionMeltEmplacedKilograms = tectonics->decompressionMeltEmplacedKilograms,
            .arcFelsicProducedKilograms = tectonics->arcFelsicProducedKilograms,
            .subductedBasaltRecycledKilograms = tectonics->subductedBasaltRecycledKilograms,
            .locallyRecycledCarbonateCarbonDioxideKilograms = tectonics->locallyRecycledCarbonateCarbonDioxideKilograms,
            .locallyRecycledPoreFluidMassKilograms = tectonics->locallyRecycledPoreFluidMassKilograms,
        };
        if (auto surfaceEvolution = detail::advanceSubstepSurfaceEvolutionInto(
                result.columns, substepInterval, volcanicForcing, inputs, result, scratch.surfaceEvolutionOutput,
                scratch.erosionClimateContext, &scratch.stepClimateCache, activeQuasiStaticBedrock,
                activeBedrockRetentionFactor);
            !surfaceEvolution) {
            return std::unexpected(std::move(surfaceEvolution.error()));
        }

        // Post-tectonics RK2 semi-Lagrangian impact catalog advection, dt-independent resurfacing survival, volcanic
        // burial, and causal macro-crater relaxation using fresh post-atmosphere screening & aeolian crater abrasion.
        const columnImpacts::ColumnImpactSurfaceResurfacing impactResurfacing{
            .cellStepResurfacingFraction = scratch.surfaceResurfacing.cellStepResurfacingFraction,
            .cellStepEruptiveBurialMeters = scratch.surfaceResurfacing.cellStepEruptiveBurialMeters,
            .cellStepErodedRockDepthMeters =
                scratch.surfaceEvolutionOutput.erosionResurfacing.cellStepErodedRockDepthMeters,
            .cellStepSedimentBurialMeters =
                scratch.surfaceEvolutionOutput.erosionResurfacing.cellStepSedimentBurialMeters,
            .cellStepAeolianCraterExposure = scratch.surfaceEvolutionOutput.cellStepAeolianCraterExposure,
            .aeolianCraterDiffusivitySquareMetersPerSecond =
                scratch.surfaceEvolutionOutput.aeolianCraterDiffusivitySquareMetersPerSecond,
        };
        if (auto catalogEvolved = columnImpacts::advectAndRelaxColumnImpactCatalog(
                result.columns, substepInterval, impactResurfacing, &scratch.newlyCreatedMacroCraters,
                inputs.cancellation, inputs.workQueue);
            !catalogEvolved) {
            return std::unexpected("Column impacts catalog: " + catalogEvolved.error());
        }

        if (auto postCatalogSynchronized = detail::completePostCatalogThermalAndParitySynchronization(
                result.columns, substepInterval, *deferredSecondThermalHalf,
                scratch.surfaceEvolutionOutput.surfaceTransportedCrustMassKilograms, inputs, result.atmosphere,
                &scratch.stepClimateCache);
            !postCatalogSynchronized) {
            return std::unexpected(std::move(postCatalogSynchronized.error()));
        }

        if (auto finalFlexureAndHydrosphere = detail::completeSubstepFinalFlexureAndHydrosphere(
                substepInterval, firstFlexureHalfDuration, substepDurationSeconds, activeQuasiStaticBedrock,
                activeBedrockRetentionFactor, inputs, scratch, result);
            !finalFlexureAndHydrosphere) {
            return std::unexpected(std::move(finalFlexureAndHydrosphere.error()));
        }

        const double substepEndSeconds = substepEnd.toDouble();
        if (result.columns.elapsedSeconds < substepEndSeconds) {
            planetColumns::ColumnMechanicalEnergyCapture elapsedAdvanceCapture(result.columns, inputs.workQueue);
            result.columns.elapsedSeconds = substepEndSeconds;
            planetColumns::reconcileColumnMechanicalEnergy(result.columns, elapsedAdvanceCapture, inputs.workQueue);
        }

        // Verify each physically distinct sub-interval individually before opposite errors across substeps can cancel.
        if (executedSubstepCount > 1U || substepCursor < intervalEnd) {
            planetColumns::PlanetColumnBalance substepEndBalance{};
            if (auto substepVerified = planetColumns::verifyPlanetColumnStepFromBalance(
                    substepStartBalance, result.columns, inputs.workQueue, &substepEndBalance, substepDurationSeconds);
                !substepVerified) {
                return std::unexpected(std::move(substepVerified.error()));
            }
            substepStartBalance = substepEndBalance;
        }
    }
    result.columns.revision = committedColumns.revision + 1U;

    // Enforce exact full-interval constituent mass, bolide KE/momentum partition, and internal energy closure.
    // When multiple substeps ran, the final substep already validated result.columns and computed substepStartBalance.
    if (executedSubstepCount > 1U) {
        if (auto verified = planetColumns::verifyPlanetColumnBalancePair(
                committedBalance, substepStartBalance, result.columns, interval.durationSeconds.toDouble());
            !verified) {
            return std::unexpected(std::move(verified.error()));
        }
        result.balance = substepStartBalance;
    } else if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(committedBalance, result.columns,
                                                                                inputs.workQueue, &result.balance,
                                                                                interval.durationSeconds.toDouble());
               !verified) {
        return std::unexpected(std::move(verified.error()));
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (auto recorded = detail::recordPlanetStepHistoryEvents(result, interval, inputs); !recorded) {
        return std::unexpected(std::move(recorded.error()));
    }
    return {};
}

std::expected<PlanetStepResult, std::string> advancePlanetColumns(const planetColumns::PlanetColumns& committedColumns,
                                                                  const time::PhysicalInterval& interval,
                                                                  const PlanetStepInputs& inputs) {
    PlanetStepResult result{};
    if (auto advanced = advancePlanetColumnsInto(committedColumns, interval, result, inputs); !advanced) {
        return std::unexpected(std::move(advanced.error()));
    }
    return result;
}

} // namespace derivean::simulation::planetEvolution
