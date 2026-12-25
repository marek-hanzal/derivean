#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvanceSubstepThermalAndBolides.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/ReconcileStepImpactCraters.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"

#include <cstdint>
#include <limits>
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

        // Pre-generate the substep's deterministic bolide stream ONCE and slice contiguous arrival spans by cursor.
        const auto substepBolides =
            columnImpacts::generateColumnBolideEventsInInterval(result.columns, substepInterval);

        auto deferredSecondThermalHalf = detail::advanceSubstepThermalAndBolides(
            result.columns, substepInterval, substepBolides, atmospherePathActiveAtStart, substepStartBalance, inputs,
            result.impacts, result.atmosphere, newlyCreatedMacroCraters.arrivalTimesSeconds);
        if (!deferredSecondThermalHalf) {
            return std::unexpected(std::move(deferredSecondThermalHalf.error()));
        }
        const std::uint32_t substepImpactFracturedEdges =
            result.impacts.newlyFracturedEdgeCount - previousImpactFracturedEdges;

        // Engine 2 (Slice 3A): Decoupled 2D spherical upper-mantle poloidal convection, basal traction, and
        // conservative horizontal mantle heat transport.
        auto mantle =
            columnMantle::evolveColumnMantle(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!mantle) {
            return std::unexpected("Column mantle: " + mantle.error());
        }
        detail::accumulateMantleSummary(result.mantle, *mantle);

        // Refresh derived isostatic thicknesses and elevation before unified visco-plastic plate evolution.
        planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);

        // Engine 3: Unified visco-plastic plate tectonics, damage evolution, crustal transport, and differentiation.
        auto tectonics = columnTectonics::evolveColumnTectonics(result.columns, substepInterval, inputs.cancellation,
                                                                inputs.workQueue, &surfaceResurfacing);
        if (!tectonics) {
            return std::unexpected("Column tectonics: " + tectonics.error());
        }
        detail::accumulateTectonicsAndFractureSummary(result.tectonics, result.fracture, *tectonics,
                                                      substepImpactFracturedEdges);

        // Engine 4: Coupled volatile & atmosphere evolution refreshing surface pressure, density, albedo, and water.
        if (detail::hasActiveAtmospherePath(result.columns)) {
            const columnAtmosphere::VolcanicAtmosphereForcing volcanicForcing{
                .ridgeBasaltEmplacedKilograms = tectonics->ridgeBasaltEmplacedKilograms,
                .decompressionMeltEmplacedKilograms = tectonics->decompressionMeltEmplacedKilograms,
                .arcFelsicProducedKilograms = tectonics->arcFelsicProducedKilograms,
                .subductedBasaltRecycledKilograms = tectonics->subductedBasaltRecycledKilograms,
            };
            auto atmosphereStep = columnAtmosphere::evolveColumnAtmosphere(
                result.columns, substepInterval, volcanicForcing, inputs.cancellation, inputs.workQueue);
            if (!atmosphereStep) {
                return std::unexpected("Column atmosphere: " + atmosphereStep.error());
            }
            detail::accumulateAtmosphereSummary(result.atmosphere, *atmosphereStep);
            planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);
        }

        // Engine 4b (Slice H1): Spatial hydrologic P-E weather cycle & Fill-Spill-Merge disconnected basins so
        // condensed oceans/lakes populate authoritative columns.waterMassKilograms BEFORE surface erosion & aeolian.
        columnHydrosphere::HydrosphereErosionClimateContext erosionClimateContext{};
        std::vector<double> substepOceanBasalHeatFlux;
        auto preAeolianHydrosphere = columnHydrosphere::evolveColumnHydrosphere(
            result.columns, substepInterval, inputs.cancellation, inputs.workQueue, true,
            inputs.enableSurfaceErosion ? &erosionClimateContext : nullptr, &substepOceanBasalHeatFlux);
        if (!preAeolianHydrosphere) {
            return std::unexpected("Column hydrosphere: " + preAeolianHydrosphere.error());
        }
        detail::accumulateHydrosphereSummary(result.hydrosphere, *preAeolianHydrosphere);

        // Engine 4c (Slice D3): Conservative deep-time fluvial stream-power incision/deposition & coastal wave
        // abrasion.
        double substepErosionTransportedMassKilograms = 0.0;
        if (inputs.enableSurfaceErosion) {
            auto erosion = columnErosion::evolveColumnSurfaceErosion(
                result.columns, substepInterval, erosionClimateContext, inputs.cancellation, inputs.workQueue);
            if (!erosion) {
                return std::unexpected("Column surface erosion: " + erosion.error());
            }
            detail::accumulateErosionSummary(result.erosion, *erosion);
            substepErosionTransportedMassKilograms = erosion->transportedCrustMassKilograms;
        }

        // Engine 3b (Slice A2): Physical aeolian wind transport & eolian crater abrasion reading the fresh post-
        // atmosphere surface pressure, air density, albedo, ocean water state, and refreshed isostatic elevation.
        double substepAeolianCraterDiffusivity = 0.0;
        double substepAeolianTransportedMassKilograms = 0.0;
        if (result.columns.parameters.enableAtmosphere && result.columns.atmosphere.surfacePressurePascals > 0.0) {
            auto aeolian = columnAeolian::evolveColumnAeolian(result.columns, substepInterval, inputs.cancellation,
                                                              inputs.workQueue);
            if (!aeolian) {
                return std::unexpected("Column aeolian: " + aeolian.error());
            }
            detail::accumulateAeolianSummary(result.aeolian, *aeolian);
            substepAeolianCraterDiffusivity = aeolian->craterAbrasionDiffusivitySquareMetersPerSecond;
            substepAeolianTransportedMassKilograms = aeolian->transportedCrustMassKilograms;
        } else {
            detail::accumulateAeolianSummary(result.aeolian, columnAeolian::ColumnAeolianStepSummary{});
        }

        // Post-tectonics RK2 semi-Lagrangian impact catalog advection, dt-independent resurfacing survival, volcanic
        // burial, and causal macro-crater relaxation using fresh post-atmosphere screening & aeolian crater abrasion.
        const columnImpacts::ColumnImpactSurfaceResurfacing impactResurfacing{
            .cellStepResurfacingFraction = surfaceResurfacing.cellStepResurfacingFraction,
            .cellStepEruptiveBurialMeters = surfaceResurfacing.cellStepEruptiveBurialMeters,
            .aeolianCraterDiffusivitySquareMetersPerSecond = substepAeolianCraterDiffusivity,
        };
        if (auto catalogEvolved = columnImpacts::advectAndRelaxColumnImpactCatalog(
                result.columns, substepInterval, impactResurfacing, &newlyCreatedMacroCraters, inputs.cancellation,
                inputs.workQueue);
            !catalogEvolved) {
            return std::unexpected("Column impacts catalog: " + catalogEvolved.error());
        }

        if (auto postCatalogSynchronized = detail::completePostCatalogThermalAndParitySynchronization(
                result.columns, substepInterval, *deferredSecondThermalHalf,
                substepAeolianTransportedMassKilograms + substepErosionTransportedMassKilograms, inputs,
                result.atmosphere);
            !postCatalogSynchronized) {
            return std::unexpected(std::move(postCatalogSynchronized.error()));
        }

        // Recompute final Airy + Pratt isostasy from updated basalt, felsic, surface iron, cratonic keel, and
        // lithosphere columns, then apply spherical elastic lithospheric flexure.
        planetColumns::computeColumnIsostasy(result.columns, inputs.workQueue);
        auto flexure =
            columnFlexure::evolveColumnFlexure(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!flexure) {
            return std::unexpected("Column flexure: " + flexure.error());
        }
        detail::accumulateFlexureSummary(result.flexure, *flexure);

        // Drain any incremental condensate from the second thermal half and re-level basins exactly over the newly
        // flexed trenches/forebulges without re-applying climate P-E duration.
        auto postFlexureHydrosphere =
            columnHydrosphere::evolveColumnHydrosphere(result.columns, substepInterval, inputs.cancellation,
                                                       inputs.workQueue, false, nullptr, &substepOceanBasalHeatFlux);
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
