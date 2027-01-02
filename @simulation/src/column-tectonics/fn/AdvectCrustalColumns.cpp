#include "column-tectonics/fn/AdvectCrustalColumns.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"
#include "column-tectonics/fn/EvaluateMetallicDiapirSegregation.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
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

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);
    scratchMemory::ScopedPooledWorkspace<CrustalAdvectionWorkspace> pooledWorkspace(workspace, cellCount, edgeCount);
    workspace.resize(cellCount, edgeCount, cellChunkCount, edgeChunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    const double substepDuration = durationSeconds / static_cast<double>(substepCount);
    const double ridgeRateFactor = -std::expm1(-substepDuration / ridgeDecompressionEmplacementTimescaleSeconds);
    const double subductionRateFactor = -std::expm1(-substepDuration / subductionRecyclingTimescaleSeconds);
    const double archeanCratonRateFactor = -std::expm1(-substepDuration / archeanTtgDifferentiationTimescaleSeconds);
    const double decompressionMeltRateFactor =
        -std::expm1(-substepDuration / decompressionMeltEmplacementTimescaleSeconds);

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
        for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
            const detail::CrustalAdvectionSubstepFlags substepFlags = detail::computeCrustalAdvectionFluxesSubstep(
                columns, *compactGeometry, edgeRiftOpeningFactor, substepDuration, gravity, felsicBuoyancyDensity,
                felsicPotentialFactor, cellChunkSize, edgeChunkSize, workspace, workQueue, elapsedSeconds,
                precomputedPlanetaryHydrationFraction);

            const std::uint8_t globalActiveLithologyMask = detail::computeCrustalAdvectionLimitersSubstep(
                columns, substepFlags, cellChunkSize, workspace, workQueue, candidateLithologyMask);

            detail::commitCrustalAdvectionSubstep(columns, substepFlags, globalActiveLithologyMask, substepDuration,
                                                  cellChunkSize, workspace, summary, workQueue, surfaceResurfacingOut,
                                                  elapsedSeconds);

            // Sparse differentiation pass (extensional MORB ridge basalt, adiabatic decompression melt, Katz 2003
            // hydrous subduction arc melting driven by edge subduction flux, gravity-scaled eclogitic root
            // delamination, and physical basalt-melting Archean TTG proto-cratons).
            differentiateCrustalColumnsSubstep(
                columns, ridgeRateFactor, subductionRateFactor, workspace.differentiationWorkspace, summary, workQueue,
                compactGeometry.get(), archeanCratonRateFactor, decompressionMeltRateFactor, surfaceResurfacingOut,
                workspace.cellEdgeSubductedBasaltMassKilograms, workspace.cellExtensionalDivergenceGate,
                workspace.cellLateralDivergenceFraction, elapsedSeconds, precomputedPlanetaryHydrationFraction);

            // Secular Rayleigh-Taylor / Stokes diapiric foundering of any excess dense metallic iron above crustal
            // yield support (Monteux et al. 2009; Golabek et al. 2009; Rubie et al. 2003), exact semigroup invariant
            // across substep duration (skipped in O(1) when Pass 1 confirmed zero surface iron across the planet).
            if (substepFlags.hasAnySurfaceIron) {
                const MetallicDiapirSegregationSummary diapirSummary =
                    evolveColumnMetallicDiapirSegregation(columns, substepDuration, workQueue);
                summary.segregatedCoreIronMassKilograms += diapirSummary.segregatedCoreIronMassKilograms;
            }

            // Subsequent substeps only re-scan lithology fields present on earlier substeps plus volcanic edifices
            // (differentiation can emplace fresh mafic/felsic volcanic edifices, never soil/veg/evaporite/glacial).
            candidateLithologyMask = static_cast<std::uint8_t>(globalActiveLithologyMask | lithologyEdificeBit);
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
