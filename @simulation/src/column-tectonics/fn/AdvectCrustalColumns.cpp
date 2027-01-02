#include "column-tectonics/fn/AdvectCrustalColumns.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"
#include "column-tectonics/fn/EvaluateMetallicDiapirSegregation.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

void CrustalAdvectionWorkspace::resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount,
                                       std::size_t edgeChunkCount) {
    differentiationWorkspace.resize(cellCount, cellChunkCount);
    if (preparedAdvectionEdges.size() != edgeCount) {
        preparedAdvectionEdges.resize(edgeCount);
        preparedCommitEdges.resize(edgeCount);
        edgeRawTransfers.resize(edgeCount);
        edgeSubductionSinks.resize(edgeCount);
    }
    if (cellSnapshots.size() != cellCount || cellLowerCrustExcessMeters.size() != cellCount) {
        cellAdvectionScalars.resize(cellCount);
        cellAdvectionGradients.resize(cellCount);
        cellHasActiveSpreading.resize(cellCount);
        cellSnapshots.resize(cellCount);
        cellLithologySnapshots.resize(cellCount);
        cellLowerCrustExcessMeters.resize(cellCount);
        cellLowerCrustDiffusivitySquareMetersPerSecond.resize(cellCount);
        cellEffectiveExcessOrogenMeters.resize(cellCount);
        cellEdgeSubductedBasaltMassKilograms.resize(cellCount);
        cellExtensionalDivergenceGate.resize(cellCount);
        cellLateralDivergenceFraction.resize(cellCount);
    }
    if (chunkHasActiveOrogen.size() != cellChunkCount) {
        chunkMaximumSubstepOutflowFraction.resize(cellChunkCount);
        chunkHasActiveOrogen.resize(cellChunkCount);
        chunkHasSurfaceIron.resize(cellChunkCount);
        chunkActiveLithologyMask.resize(cellChunkCount);
        chunkSubductedVegetationCarbon.resize(cellChunkCount);
        chunkSubductedCarbonateCarbonDioxide.resize(cellChunkCount);
        chunkSubductedEvaporiteSalt.resize(cellChunkCount);
        chunkSubductedPoreFluid.resize(cellChunkCount);
        chunkSubductedSurfaceExchange.resize(cellChunkCount);
        chunkSubductedDeltaVolatileEnergy.resize(cellChunkCount);
        chunkSubductedCoreIronMass.resize(cellChunkCount);
        chunkSubductedCoreIronEnergy.resize(cellChunkCount);
    }
    if (chunkHasEdgeSubduction.size() != edgeChunkCount) {
        chunkHasEdgeSubduction.resize(edgeChunkCount);
    }
}

void advectAndDifferentiateCrustalColumnsWithWorkspace(
    planetColumns::PlanetColumns& columns, std::span<const double> edgeNormalVelocityMetersPerSecond,
    double durationSeconds, std::uint32_t substepCount, ColumnTectonicsStepSummary& summary,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue, std::span<const double> edgeRiftOpeningFactor,
    ColumnSurfaceResurfacingOutput* surfaceResurfacingOut, double elapsedSeconds,
    std::span<const double> edgeConvergenceMetersPerSecond, std::span<const double> edgeYieldFraction) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (cellCount == 0U || substepCount == 0U) {
        return;
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);
    scratchMemory::ScopedPooledWorkspace<CrustalAdvectionWorkspace> pooledWorkspace(workspace, cellCount, edgeCount);
    workspace.resize(cellCount, edgeCount, cellChunkCount, edgeChunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    const double substepDuration = durationSeconds / static_cast<double>(substepCount);
    const double ridgeRateFactor = -std::expm1(-durationSeconds / ridgeDecompressionEmplacementTimescaleSeconds);
    const double subductionRateFactor = -std::expm1(-durationSeconds / subductionRecyclingTimescaleSeconds);
    const double archeanCratonRateFactor = -std::expm1(-durationSeconds / archeanTtgDifferentiationTimescaleSeconds);
    const double decompressionMeltRateFactor =
        -std::expm1(-durationSeconds / decompressionMeltEmplacementTimescaleSeconds);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicPotentialFactor = 0.5 * gravity * felsicBuoyancyDensity;
    const double precomputedPlanetaryHydrationFraction =
        planetColumns::computePlanetaryMeanSurfaceHydrationFraction(columns, workQueue);

    detail::prepareCrustalAdvectionEdges(columns, edgeNormalVelocityMetersPerSecond, edgeRiftOpeningFactor,
                                         edgeConvergenceMetersPerSecond, edgeYieldFraction, substepDuration,
                                         edgeChunkSize, workspace, workQueue);

    // Choose the largest donor-safe stratigraphy advection batch size (up to 4 bulk substeps per 16-layer flush)
    // whose worst-case cumulative cell outflow stays strictly inside the 0.92 donor batch budget.
    std::uint32_t stratigraphyBatchSize = 1U;
    if (substepCount > 1U) {
        const double maximumSubstepOutflowFraction =
            detail::computeMaximumSubstepCellOutflowFraction(columns, cellChunkSize, workspace, workQueue);
        constexpr double targetBatchOutflowBudget = 0.86;
        stratigraphyBatchSize =
            std::clamp(static_cast<std::uint32_t>(
                           std::floor(targetBatchOutflowBudget / std::max(maximumSubstepOutflowFraction, 1.0e-6))),
                       1U, std::min(substepCount, 4U));
        if (stratigraphyBatchSize > 1U && workspace.cellStratigraphyBatchState.size() != cellCount) {
            workspace.cellStratigraphyBatchState.resize(cellCount);
        }
    }

    struct ScopedDeferExposedSurfaceRefresh {
        columnStratigraphy::ColumnStratigraphyState& stratigraphy;
        bool previousValue = false;

        explicit ScopedDeferExposedSurfaceRefresh(columnStratigraphy::ColumnStratigraphyState& target) noexcept
            : stratigraphy(target), previousValue(target.deferExposedSurfaceRefresh) {
            stratigraphy.deferExposedSurfaceRefresh = true;
        }

        ~ScopedDeferExposedSurfaceRefresh() noexcept {
            stratigraphy.deferExposedSurfaceRefresh = previousValue;
        }
    };

    {
        const ScopedDeferExposedSurfaceRefresh deferExposedGuard(columns.stratigraphy);
        std::uint8_t candidateLithologyMask = allActiveOverlayLithologyBits;
        bool anySubstepHasSurfaceIron = false;
        for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
            const std::uint32_t substepInBatch = (stratigraphyBatchSize > 1U) ? (substep % stratigraphyBatchSize) : 0U;
            const bool isSingleSubstepTail = (substepInBatch == 0U) && (substep + 1U == substepCount);
            const bool useBatchedOnThisSubstep = (stratigraphyBatchSize > 1U) && !isSingleSubstepTail;
            const StratigraphyBatchControl batchControl{
                .useBatchedStratigraphy = useBatchedOnThisSubstep,
                .isBatchStartSubstep = useBatchedOnThisSubstep && (substepInBatch == 0U),
                .isBatchFlushSubstep = !useBatchedOnThisSubstep || (substepInBatch + 1U == stratigraphyBatchSize) ||
                                       (substep + 1U == substepCount),
            };

            const detail::CrustalAdvectionSubstepFlags substepFlags = detail::computeCrustalAdvectionFluxesSubstep(
                columns, *compactGeometry, edgeRiftOpeningFactor, substepDuration, gravity, felsicBuoyancyDensity,
                felsicPotentialFactor, cellChunkSize, edgeChunkSize, workspace, workQueue, elapsedSeconds,
                precomputedPlanetaryHydrationFraction);
            anySubstepHasSurfaceIron = anySubstepHasSurfaceIron || substepFlags.hasAnySurfaceIron;

            const std::uint8_t globalActiveLithologyMask = detail::computeCrustalAdvectionLimitersSubstep(
                columns, substepFlags, cellChunkSize, workspace, workQueue, candidateLithologyMask, batchControl);

            detail::commitCrustalAdvectionSubstep(columns, substepFlags, globalActiveLithologyMask, substepDuration,
                                                  cellChunkSize, workspace, summary, workQueue, surfaceResurfacingOut,
                                                  elapsedSeconds, substep > 0U, batchControl);

            // Subsequent advection substeps only re-scan lithology fields present on earlier substeps since magmatic
            // differentiation runs once after the advection loop completes.
            candidateLithologyMask = globalActiveLithologyMask;
        }

        // Evaluate semigroup-invariant sparse crustal differentiation (extensional MORB ridge basalt, adiabatic
        // decompression melt, Katz 2003 hydrous subduction arcs from accumulated edge-subducted basalt mass,
        // gravity-scaled eclogitic root delamination, and Archean basalt-melting TTG proto-cratons) once per coupled
        // subcycle instead of repeating full-planet passes on every CFL advection substep.
        differentiateCrustalColumnsSubstep(
            columns, ridgeRateFactor, subductionRateFactor, workspace.differentiationWorkspace, summary, workQueue,
            compactGeometry.get(), archeanCratonRateFactor, decompressionMeltRateFactor, surfaceResurfacingOut,
            workspace.cellEdgeSubductedBasaltMassKilograms, workspace.cellExtensionalDivergenceGate,
            workspace.cellLateralDivergenceFraction, elapsedSeconds, precomputedPlanetaryHydrationFraction);

        // Secular Rayleigh-Taylor / Stokes diapiric foundering of any excess dense metallic iron above crustal
        // yield support (Monteux et al. 2009; Golabek et al. 2009; Rubie et al. 2003), exact semigroup invariant
        // across subcycle duration (skipped in O(1) when Pass 1 confirmed zero surface iron across the planet).
        if (anySubstepHasSurfaceIron) {
            const MetallicDiapirSegregationSummary diapirSummary =
                evolveColumnMetallicDiapirSegregation(columns, durationSeconds, workQueue);
            summary.segregatedCoreIronMassKilograms += diapirSummary.segregatedCoreIronMassKilograms;
        }
    }

    // Recompute exposed-surface horizon masks once after all advection/differentiation substeps complete, reflecting
    // the final committed strata and imprinted brittle damage with zero intermediate substep overhead.
    if (!columns.stratigraphy.deferExposedSurfaceRefresh) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                columnStratigraphy::refreshColumnStratigraphyExposedSurfaceRange(columns.stratigraphy, beginIndex,
                                                                                 endIndex);
            });
    }
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
}

void advectAndDifferentiateCrustalColumns(planetColumns::PlanetColumns& columns,
                                          std::span<const double> edgeNormalVelocityMetersPerSecond,
                                          double durationSeconds, std::uint32_t substepCount,
                                          ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                          std::span<const double> edgeRiftOpeningFactor,
                                          ColumnSurfaceResurfacingOutput* surfaceResurfacingOut, double elapsedSeconds,
                                          std::span<const double> edgeConvergenceMetersPerSecond,
                                          std::span<const double> edgeYieldFraction) {
    // Thread-local persistent workspace eliminates ~24 MB heap allocation + page-fault churn on every tectonic step.
    thread_local scratchMemory::ManagedThreadLocalScratch<CrustalAdvectionWorkspace> reusableWorkspaceScratch{};
    advectAndDifferentiateCrustalColumnsWithWorkspace(columns, edgeNormalVelocityMetersPerSecond, durationSeconds,
                                                      substepCount, summary, reusableWorkspaceScratch.get(), workQueue,
                                                      edgeRiftOpeningFactor, surfaceResurfacingOut, elapsedSeconds,
                                                      edgeConvergenceMetersPerSecond, edgeYieldFraction);
}

} // namespace derivean::simulation::columnTectonics
