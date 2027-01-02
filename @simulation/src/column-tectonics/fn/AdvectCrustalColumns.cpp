// Cohesive crustal advection and differentiation driver orchestrating Osher & Sanders (1983) / Berger & Oliger (1984)
// two-level active-set local time-stepping with automatic >80% dense fallback and batched 16-layer stratigraphy flushes
// (293 lines).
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

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {
namespace {

[[nodiscard]] std::uint32_t chooseDonorSafeStratigraphyBatchSize(const planetColumns::PlanetColumns& columns,
                                                                 std::uint32_t batchedSubstepCount,
                                                                 std::size_t cellChunkSize,
                                                                 CrustalAdvectionWorkspace& workspace,
                                                                 core::WorkQueue* workQueue, bool activeSubsetOnly) {
    if (batchedSubstepCount <= 1U) {
        return 1U;
    }
    const double maximumSubstepOutflowFraction = detail::computeMaximumSubstepCellOutflowFraction(
        columns, cellChunkSize, workspace, workQueue, activeSubsetOnly);
    constexpr double targetBatchOutflowBudget = 0.86;
    const std::uint32_t batchSize =
        std::clamp(static_cast<std::uint32_t>(
                       std::floor(targetBatchOutflowBudget / std::max(maximumSubstepOutflowFraction, 1.0e-6))),
                   1U, std::min(batchedSubstepCount, 4U));
    if (batchSize > 1U && workspace.cellStratigraphyBatchState.size() != columns.columnCount()) {
        workspace.cellStratigraphyBatchState.resize(columns.columnCount());
    }
    return batchSize;
}

[[nodiscard]] StratigraphyBatchControl makeStratigraphyBatchControl(std::uint32_t substepOffsetInLoop,
                                                                    std::uint32_t totalSubstepsInLoop,
                                                                    std::uint32_t stratigraphyBatchSize) noexcept {
    const std::uint32_t substepInBatch =
        (stratigraphyBatchSize > 1U) ? (substepOffsetInLoop % stratigraphyBatchSize) : 0U;
    const bool isSingleSubstepTail = (substepInBatch == 0U) && (substepOffsetInLoop + 1U == totalSubstepsInLoop);
    const bool useBatchedOnThisSubstep = (stratigraphyBatchSize > 1U) && !isSingleSubstepTail;
    return StratigraphyBatchControl{
        .useBatchedStratigraphy = useBatchedOnThisSubstep,
        .isBatchStartSubstep = useBatchedOnThisSubstep && (substepInBatch == 0U),
        .isBatchFlushSubstep = !useBatchedOnThisSubstep || (substepInBatch + 1U == stratigraphyBatchSize) ||
                               (substepOffsetInLoop + 1U == totalSubstepsInLoop),
    };
}

} // namespace

void CrustalAdvectionWorkspace::ensureChunkStorageCapacity(std::size_t minimumCellChunkCount,
                                                           std::size_t minimumEdgeChunkCount) {
    if (chunkHasActiveOrogen.size() < minimumCellChunkCount) {
        chunkMaximumSubstepOutflowFraction.resize(minimumCellChunkCount);
        chunkHasActiveOrogen.resize(minimumCellChunkCount);
        chunkHasSurfaceIron.resize(minimumCellChunkCount);
        chunkActiveLithologyMask.resize(minimumCellChunkCount);
        chunkSubductedVegetationCarbon.resize(minimumCellChunkCount);
        chunkSubductedCarbonateCarbonDioxide.resize(minimumCellChunkCount);
        chunkSubductedEvaporiteSalt.resize(minimumCellChunkCount);
        chunkSubductedPoreFluid.resize(minimumCellChunkCount);
        chunkSubductedSurfaceExchange.resize(minimumCellChunkCount);
        chunkSubductedDeltaVolatileEnergy.resize(minimumCellChunkCount);
        chunkSubductedCoreIronMass.resize(minimumCellChunkCount);
        chunkSubductedCoreIronEnergy.resize(minimumCellChunkCount);
    }
    if (chunkHasEdgeSubduction.size() < minimumEdgeChunkCount) {
        chunkHasEdgeSubduction.resize(minimumEdgeChunkCount);
    }
}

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
    ensureChunkStorageCapacity(cellChunkCount, edgeChunkCount);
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

    // Evaluate substep-0 cell MUSCL gradients & Bird (1991) spreading properties once before active-set classification
    // so the classifier reuses Pass-1 outputs directly with zero duplicate spreading evaluations.
    const detail::CrustalAdvectionSubstepFlags initialCellFlags = detail::computeCrustalAdvectionCellPropertiesSubstep(
        columns, *compactGeometry, edgeRiftOpeningFactor, gravity, felsicBuoyancyDensity, felsicPotentialFactor,
        cellChunkSize, workspace, workQueue, elapsedSeconds, precomputedPlanetaryHydrationFraction, false);

    const CrustalAdvectionLocalTimeStepSchedule localTimeStepSchedule = detail::classifyCrustalAdvectionActiveSet(
        columns, *compactGeometry, edgeNormalVelocityMetersPerSecond, edgeRiftOpeningFactor,
        edgeConvergenceMetersPerSecond, edgeYieldFraction, initialCellFlags, durationSeconds, substepCount,
        cellChunkSize, edgeChunkSize, workspace, workQueue);

    detail::prepareCrustalAdvectionEdges(columns, edgeNormalVelocityMetersPerSecond, edgeRiftOpeningFactor,
                                         edgeConvergenceMetersPerSecond, edgeYieldFraction, substepDuration,
                                         edgeChunkSize, workspace, workQueue, &localTimeStepSchedule);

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
        bool anySubstepHasSurfaceIron = initialCellFlags.hasAnySurfaceIron;

        if (localTimeStepSchedule.useActiveSetLocalTimeStepping) {
            // Substep 0: full-planet mixed coarse/fine pass committing coarse-interior edges once at durationSeconds
            // and active edges at substepDuration with a single full-planet stratigraphy flush.
            const detail::CrustalAdvectionSubstepFlags substepZeroFlags =
                detail::computeCrustalAdvectionEdgeFluxesSubstep(columns, *compactGeometry, initialCellFlags,
                                                                 substepDuration, edgeChunkSize, workspace, workQueue,
                                                                 &localTimeStepSchedule, false);
            const std::uint8_t substepZeroLithologyMask = detail::computeCrustalAdvectionLimitersSubstep(
                columns, substepZeroFlags, cellChunkSize, workspace, workQueue, candidateLithologyMask,
                StratigraphyBatchControl{}, false);
            detail::commitCrustalAdvectionSubstep(columns, substepZeroFlags, substepZeroLithologyMask, substepDuration,
                                                  cellChunkSize, workspace, summary, workQueue, surfaceResurfacingOut,
                                                  elapsedSeconds, false, StratigraphyBatchControl{},
                                                  &localTimeStepSchedule, false);
            candidateLithologyMask = substepZeroLithologyMask;

            // Substeps 1..substepCount-1: strictly active fine+halo cells and active edges with O(active) stratigraphy
            // snapshots (leaving quiescent coarse columns untouched in both bulk scalars and 16-layer stratigraphy).
            const std::uint32_t remainingActiveSubsteps = substepCount - 1U;
            if (localTimeStepSchedule.activeAndHaloCellCount > 0U && remainingActiveSubsteps > 0U) {
                const std::uint32_t activeStratigraphyBatchSize = chooseDonorSafeStratigraphyBatchSize(
                    columns, remainingActiveSubsteps, cellChunkSize, workspace, workQueue, true);
                for (std::uint32_t activeSubstep = 0U; activeSubstep < remainingActiveSubsteps; ++activeSubstep) {
                    const StratigraphyBatchControl batchControl = makeStratigraphyBatchControl(
                        activeSubstep, remainingActiveSubsteps, activeStratigraphyBatchSize);
                    const detail::CrustalAdvectionSubstepFlags cellFlags =
                        detail::computeCrustalAdvectionCellPropertiesSubstep(
                            columns, *compactGeometry, edgeRiftOpeningFactor, gravity, felsicBuoyancyDensity,
                            felsicPotentialFactor, cellChunkSize, workspace, workQueue, elapsedSeconds,
                            precomputedPlanetaryHydrationFraction, true);
                    anySubstepHasSurfaceIron = anySubstepHasSurfaceIron || cellFlags.hasAnySurfaceIron;
                    const detail::CrustalAdvectionSubstepFlags substepFlags =
                        detail::computeCrustalAdvectionEdgeFluxesSubstep(columns, *compactGeometry, cellFlags,
                                                                         substepDuration, edgeChunkSize, workspace,
                                                                         workQueue, &localTimeStepSchedule, true);
                    const std::uint8_t activeLithologyMask = detail::computeCrustalAdvectionLimitersSubstep(
                        columns, substepFlags, cellChunkSize, workspace, workQueue, candidateLithologyMask,
                        batchControl, true);
                    detail::commitCrustalAdvectionSubstep(columns, substepFlags, activeLithologyMask, substepDuration,
                                                          cellChunkSize, workspace, summary, workQueue,
                                                          surfaceResurfacingOut, elapsedSeconds, true, batchControl,
                                                          &localTimeStepSchedule, true);
                    candidateLithologyMask = activeLithologyMask;
                }
            }
        } else {
            const std::uint32_t stratigraphyBatchSize =
                chooseDonorSafeStratigraphyBatchSize(columns, substepCount, cellChunkSize, workspace, workQueue, false);
            for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
                const StratigraphyBatchControl batchControl =
                    makeStratigraphyBatchControl(substep, substepCount, stratigraphyBatchSize);
                const detail::CrustalAdvectionSubstepFlags cellFlags =
                    (substep == 0U) ? initialCellFlags
                                    : detail::computeCrustalAdvectionCellPropertiesSubstep(
                                          columns, *compactGeometry, edgeRiftOpeningFactor, gravity,
                                          felsicBuoyancyDensity, felsicPotentialFactor, cellChunkSize, workspace,
                                          workQueue, elapsedSeconds, precomputedPlanetaryHydrationFraction, false);
                anySubstepHasSurfaceIron = anySubstepHasSurfaceIron || cellFlags.hasAnySurfaceIron;
                const detail::CrustalAdvectionSubstepFlags substepFlags =
                    detail::computeCrustalAdvectionEdgeFluxesSubstep(columns, *compactGeometry, cellFlags,
                                                                     substepDuration, edgeChunkSize, workspace,
                                                                     workQueue, nullptr, false);
                const std::uint8_t globalActiveLithologyMask = detail::computeCrustalAdvectionLimitersSubstep(
                    columns, substepFlags, cellChunkSize, workspace, workQueue, candidateLithologyMask, batchControl,
                    false);
                detail::commitCrustalAdvectionSubstep(columns, substepFlags, globalActiveLithologyMask, substepDuration,
                                                      cellChunkSize, workspace, summary, workQueue,
                                                      surfaceResurfacingOut, elapsedSeconds, substep > 0U, batchControl,
                                                      nullptr, false);
                candidateLithologyMask = globalActiveLithologyMask;
            }
        }

        differentiateCrustalColumnsSubstep(
            columns, ridgeRateFactor, subductionRateFactor, workspace.differentiationWorkspace, summary, workQueue,
            compactGeometry.get(), archeanCratonRateFactor, decompressionMeltRateFactor, surfaceResurfacingOut,
            workspace.cellEdgeSubductedBasaltMassKilograms, workspace.cellExtensionalDivergenceGate,
            workspace.cellLateralDivergenceFraction, elapsedSeconds, precomputedPlanetaryHydrationFraction);

        if (anySubstepHasSurfaceIron) {
            const MetallicDiapirSegregationSummary diapirSummary =
                evolveColumnMetallicDiapirSegregation(columns, durationSeconds, workQueue);
            summary.segregatedCoreIronMassKilograms += diapirSummary.segregatedCoreIronMassKilograms;
        }
    }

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
    thread_local scratchMemory::ManagedThreadLocalScratch<CrustalAdvectionWorkspace> reusableWorkspaceScratch{};
    advectAndDifferentiateCrustalColumnsWithWorkspace(columns, edgeNormalVelocityMetersPerSecond, durationSeconds,
                                                      substepCount, summary, reusableWorkspaceScratch.get(), workQueue,
                                                      edgeRiftOpeningFactor, surfaceResurfacingOut, elapsedSeconds,
                                                      edgeConvergenceMetersPerSecond, edgeYieldFraction);
}

} // namespace derivean::simulation::columnTectonics
