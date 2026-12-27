#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "column-atmosphere/schema/VolcanicAtmosphereForcing.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvanceSubstepSurfaceEvolution.hpp"
#include "planet-evolution/fn/AdvanceSubstepThermalAndBolides.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"
#include "planet-evolution/fn/ReconcileStepImpactCraters.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::planetEvolution {

std::expected<PlanetStepResult, std::string> advancePlanetColumns(const planetColumns::PlanetColumns& committedColumns,
                                                                  const time::PhysicalInterval& interval,
                                                                  const PlanetStepInputs& inputs) {
    if (interval.durationSeconds <= time::ExactSeconds{0}) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (committedColumns.revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Planet revision exhausted");
    }
    if (inputs.historyLedger && !inputs.historyLedger->hasActiveCandidate()) {
        return std::unexpected("Planet step requires an open history candidate");
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    planetColumns::PlanetColumnBalance committedBalance{};
    if (inputs.precomputedCommittedBalance != nullptr) {
        if (auto valid = planetColumns::validatePlanetColumnsState(committedColumns, inputs.workQueue); !valid) {
            return std::unexpected(std::move(valid.error()));
        }
        committedBalance = *inputs.precomputedCommittedBalance;
    } else {
        auto validatedCommitted =
            planetColumns::validateAndComputePlanetColumnBalance(committedColumns, inputs.workQueue);
        if (!validatedCommitted) {
            return std::unexpected(std::move(validatedCommitted.error()));
        }
        committedBalance = *validatedCommitted;
    }
    planetColumns::PlanetColumnBalance substepStartBalance = committedBalance;

    PlanetStepResult result{};
    result.columns = committedColumns;

    columnTectonics::ColumnSurfaceResurfacingOutput surfaceResurfacing{};
    columnImpacts::NewlyCreatedMacroCraters newlyCreatedMacroCraters{};
    time::ExactSeconds substepCursor = interval.beginSeconds;
    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    std::uint32_t executedSubstepCount = 0U;

    while (substepCursor < intervalEnd) {
        const bool atmospherePathActiveAtStart = detail::hasActiveAtmospherePath(result.columns);
        const time::ExactSeconds substepEnd = detail::computeNextCoupledSubstepEnd(
            result.columns, substepCursor, intervalEnd, atmospherePathActiveAtStart);
        const time::PhysicalInterval substepInterval{
            .beginSeconds = substepCursor,
            .durationSeconds = substepEnd - substepCursor,
        };
        substepCursor = substepEnd;
        ++executedSubstepCount;

        newlyCreatedMacroCraters.firstNewMacroCraterIndex = result.columns.impactCraters.macroCraters.size();
        newlyCreatedMacroCraters.arrivalTimesSeconds.clear();
        const std::uint32_t previousImpactFracturedEdges = result.impacts.newlyFracturedEdgeCount;
        const std::uint64_t previousResolvedBasinCount = result.impacts.resolvedBasinCount;
        const double substepDurationSeconds = substepInterval.durationSeconds.toDouble();
        constexpr double asthenosphericRelaxationCaptureHorizonSeconds =
            100.0 * columnFlexure::asthenosphericFlexuralRelaxationTimescaleSeconds;
        QuasiStaticBedrockSnapshot bedrockSnapshot{};
        if (substepDurationSeconds < asthenosphericRelaxationCaptureHorizonSeconds &&
            !detail::hasActiveFluidLidSolidification(result.columns)) {
            bedrockSnapshot = detail::captureQuasiStaticBedrockSnapshot(result.columns, inputs.workQueue);
        }

        // Pre-generate the substep's deterministic bolide stream ONCE and slice contiguous arrival spans by cursor.
        const auto substepBolides =
            columnImpacts::generateColumnBolideEventsInInterval(result.columns, substepInterval);
        columnClimate::StepClimateTransferCache stepClimateCache{};

        auto deferredSecondThermalHalf = detail::advanceSubstepThermalAndBolides(
            result.columns, substepInterval, substepBolides, atmospherePathActiveAtStart, substepStartBalance, inputs,
            result.impacts, result.atmosphere, newlyCreatedMacroCraters.arrivalTimesSeconds, &stepClimateCache);
        if (!deferredSecondThermalHalf) {
            return std::unexpected(std::move(deferredSecondThermalHalf.error()));
        }
        const std::uint32_t substepImpactFracturedEdges =
            result.impacts.newlyFracturedEdgeCount - previousImpactFracturedEdges;
        const bool canRelaxFromPriorBedrock = bedrockSnapshot.captured &&
                                              (result.impacts.resolvedBasinCount == previousResolvedBasinCount) &&
                                              !detail::hasActiveFluidLidSolidification(result.columns);
        const double asthenosphericRetentionDecay =
            canRelaxFromPriorBedrock
                ? std::exp(-substepDurationSeconds / columnFlexure::asthenosphericFlexuralRelaxationTimescaleSeconds)
                : 0.0;
        const double activeBedrockRetentionFactor =
            asthenosphericRetentionDecay > 1.0e-12 ? asthenosphericRetentionDecay : 0.0;
        const QuasiStaticBedrockSnapshot* activeQuasiStaticBedrock =
            activeBedrockRetentionFactor > 0.0 ? &bedrockSnapshot : nullptr;

        // Engine 2 (Slice 3A): Decoupled 2D spherical upper-mantle poloidal convection, basal traction, and
        // conservative horizontal mantle heat transport.
        auto mantle =
            columnMantle::evolveColumnMantle(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!mantle) {
            return std::unexpected("Column mantle: " + mantle.error());
        }
        detail::accumulateMantleSummary(result.mantle, *mantle);

        // Refresh derived isostatic thicknesses and elevation before unified visco-plastic plate evolution.
        if (activeQuasiStaticBedrock != nullptr) {
            detail::refreshQuasiStaticBedrockElevation(result.columns, *activeQuasiStaticBedrock,
                                                       activeBedrockRetentionFactor, inputs.workQueue);
        } else {
            planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);
        }

        // Engine 3: Unified visco-plastic plate tectonics, damage evolution, crustal transport, and differentiation.
        auto tectonics = columnTectonics::evolveColumnTectonics(result.columns, substepInterval, inputs.cancellation,
                                                                inputs.workQueue, &surfaceResurfacing,
                                                                activeQuasiStaticBedrock == nullptr);
        if (!tectonics) {
            return std::unexpected("Column tectonics: " + tectonics.error());
        }
        detail::accumulateTectonicsAndFractureSummary(result.tectonics, result.fracture, *tectonics,
                                                      substepImpactFracturedEdges);
        if (activeQuasiStaticBedrock != nullptr) {
            detail::refreshQuasiStaticBedrockElevation(result.columns, *activeQuasiStaticBedrock,
                                                       activeBedrockRetentionFactor, inputs.workQueue);
        }

        // Engines 4..4d & 3b: Atmosphere, hydrosphere, biosphere redox, surface erosion, and aeolian transport.
        const columnAtmosphere::VolcanicAtmosphereForcing volcanicForcing{
            .ridgeBasaltEmplacedKilograms = tectonics->ridgeBasaltEmplacedKilograms,
            .decompressionMeltEmplacedKilograms = tectonics->decompressionMeltEmplacedKilograms,
            .arcFelsicProducedKilograms = tectonics->arcFelsicProducedKilograms,
            .subductedBasaltRecycledKilograms = tectonics->subductedBasaltRecycledKilograms,
        };
        auto surfaceEvolution = detail::advanceSubstepSurfaceEvolution(
            result.columns, substepInterval, volcanicForcing, inputs, result, &stepClimateCache,
            activeQuasiStaticBedrock, activeBedrockRetentionFactor);
        if (!surfaceEvolution) {
            return std::unexpected(std::move(surfaceEvolution.error()));
        }

        // Post-tectonics RK2 semi-Lagrangian impact catalog advection, dt-independent resurfacing survival, volcanic
        // burial, and causal macro-crater relaxation using fresh post-atmosphere screening & aeolian crater abrasion.
        const columnImpacts::ColumnImpactSurfaceResurfacing impactResurfacing{
            .cellStepResurfacingFraction = surfaceResurfacing.cellStepResurfacingFraction,
            .cellStepEruptiveBurialMeters = surfaceResurfacing.cellStepEruptiveBurialMeters,
            .cellStepErodedRockDepthMeters = surfaceEvolution->erosionResurfacing.cellStepErodedRockDepthMeters,
            .cellStepSedimentBurialMeters = surfaceEvolution->erosionResurfacing.cellStepSedimentBurialMeters,
            .aeolianCraterDiffusivitySquareMetersPerSecond =
                surfaceEvolution->aeolianCraterDiffusivitySquareMetersPerSecond,
        };
        if (auto catalogEvolved = columnImpacts::advectAndRelaxColumnImpactCatalog(
                result.columns, substepInterval, impactResurfacing, &newlyCreatedMacroCraters, inputs.cancellation,
                inputs.workQueue);
            !catalogEvolved) {
            return std::unexpected("Column impacts catalog: " + catalogEvolved.error());
        }

        if (auto postCatalogSynchronized = detail::completePostCatalogThermalAndParitySynchronization(
                result.columns, substepInterval, *deferredSecondThermalHalf,
                surfaceEvolution->surfaceTransportedCrustMassKilograms, inputs, result.atmosphere, &stepClimateCache);
            !postCatalogSynchronized) {
            return std::unexpected(std::move(postCatalogSynchronized.error()));
        }

        // Recompute final Airy + Pratt isostasy from updated basalt, felsic, surface iron, cratonic keel, and
        // lithosphere columns, then apply spherical elastic lithospheric flexure.
        if (activeQuasiStaticBedrock != nullptr) {
            detail::refreshQuasiStaticBedrockElevation(result.columns, *activeQuasiStaticBedrock,
                                                       activeBedrockRetentionFactor, inputs.workQueue);
        } else {
            planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);
        }
        const std::span<const double> priorFlexureForSolve =
            canRelaxFromPriorBedrock ? std::span<const double>(bedrockSnapshot.flexuralDeflectionMeters)
                                     : std::span<const double>{};
        auto flexure = columnFlexure::evolveColumnFlexure(result.columns, substepInterval, inputs.cancellation,
                                                          inputs.workQueue, priorFlexureForSolve);
        if (!flexure) {
            return std::unexpected("Column flexure: " + flexure.error());
        }
        detail::accumulateFlexureSummary(result.flexure, *flexure);

        // Drain any incremental condensate from the second thermal half and re-level basins exactly over the newly
        // flexed trenches/forebulges without re-applying climate P-E duration.
        auto postFlexureHydrosphere = columnHydrosphere::evolveColumnHydrosphere(
            result.columns, substepInterval, inputs.cancellation, inputs.workQueue, false, nullptr,
            &surfaceEvolution->substepOceanBasalHeatFlux, &stepClimateCache, 0.5 * substepDurationSeconds);
        if (!postFlexureHydrosphere) {
            return std::unexpected("Column hydrosphere (post-flexure): " + postFlexureHydrosphere.error());
        }
        detail::accumulateHydrosphereSummary(result.hydrosphere, *postFlexureHydrosphere);

        // Verify each physically distinct sub-interval individually before opposite errors across substeps can cancel.
        if (executedSubstepCount > 1U || substepCursor < intervalEnd) {
            planetColumns::PlanetColumnBalance substepEndBalance{};
            if (auto substepVerified = planetColumns::verifyPlanetColumnStepFromBalance(
                    substepStartBalance, result.columns, inputs.workQueue, &substepEndBalance);
                !substepVerified) {
                return std::unexpected(std::move(substepVerified.error()));
            }
            substepStartBalance = substepEndBalance;
        }
    }
    result.columns.revision = committedColumns.revision + 1U;

    // Enforce exact full-interval constituent mass, bolide KE/momentum partition, and internal energy closure.
    if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(committedBalance, result.columns,
                                                                         inputs.workQueue, &result.balance);
        !verified) {
        return std::unexpected(std::move(verified.error()));
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (auto recorded = detail::recordPlanetStepHistoryEvents(result, interval, inputs); !recorded) {
        return std::unexpected(std::move(recorded.error()));
    }
    return result;
}

} // namespace derivean::simulation::planetEvolution
