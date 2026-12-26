#include "column-tectonics/fn/AdvectCrustalColumns.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

void CrustalAdvectionWorkspace::resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount) {
    scalarGradients.resize(cellCount);
    differentiationWorkspace.resize(cellCount, cellChunkCount);
    if (preparedAdvectionEdges.size() != edgeCount) {
        preparedAdvectionEdges.resize(edgeCount);
        preparedCommitEdges.resize(edgeCount);
        edgeRawTransfers.resize(edgeCount);
    }
    if (cellSnapshots.size() != cellCount) {
        cellAdvectionScalars.resize(cellCount);
        cellAdvectionGradients.resize(cellCount);
        cellHasActiveSpreading.resize(cellCount);
        cellSnapshots.resize(cellCount);
        cellLithologySnapshots.resize(cellCount);
        cellDenudationExcessMeters.resize(cellCount);
        cellDenudationDiffusivitySquareMetersPerSecond.resize(cellCount);
        cellLowerCrustExcessMeters.resize(cellCount);
        cellLowerCrustDiffusivitySquareMetersPerSecond.resize(cellCount);
        cellEffectiveExcessOrogenMeters.resize(cellCount);
    }
    if (chunkHasActiveOrogen.size() != cellChunkCount) {
        chunkHasActiveOrogen.resize(cellChunkCount);
        chunkHasSurfaceIron.resize(cellChunkCount);
        chunkActiveLithologyMask.resize(cellChunkCount);
    }
}

void advectAndDifferentiateCrustalColumnsWithWorkspace(planetColumns::PlanetColumns& columns,
                                                       std::span<const double> edgeNormalVelocityMetersPerSecond,
                                                       double durationSeconds, std::uint32_t substepCount,
                                                       ColumnTectonicsStepSummary& summary,
                                                       CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue,
                                                       std::span<const double> edgeRiftOpeningFactor,
                                                       ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (cellCount == 0U || substepCount == 0U) {
        return;
    }

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    workspace.resize(cellCount, edgeCount, cellChunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    const double substepDuration = durationSeconds / static_cast<double>(substepCount);
    const double ridgeRateFactor = 1.0 - std::exp(-substepDuration / ridgeDecompressionEmplacementTimescaleSeconds);
    const double subductionRateFactor = 1.0 - std::exp(-substepDuration / subductionRecyclingTimescaleSeconds);
    const double archeanCratonRateFactor = 1.0 - std::exp(-substepDuration / archeanTtgDifferentiationTimescaleSeconds);
    const double decompressionMeltRateFactor =
        1.0 - std::exp(-substepDuration / decompressionMeltEmplacementTimescaleSeconds);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicPotentialFactor = 0.5 * gravity * felsicBuoyancyDensity;

    detail::prepareCrustalAdvectionEdges(grid, edgeNormalVelocityMetersPerSecond, edgeRiftOpeningFactor,
                                         substepDuration, edgeChunkSize, workspace, workQueue);

    std::uint8_t candidateLithologyMask = 0xFFU;
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        const detail::CrustalAdvectionSubstepFlags substepFlags = detail::computeCrustalAdvectionFluxesSubstep(
            columns, *compactGeometry, edgeRiftOpeningFactor, substepDuration, gravity, felsicBuoyancyDensity,
            felsicPotentialFactor, cellChunkSize, edgeChunkSize, workspace, workQueue);

        const std::uint8_t globalActiveLithologyMask = detail::computeCrustalAdvectionLimitersSubstep(
            columns, substepFlags, cellChunkSize, workspace, workQueue, candidateLithologyMask);

        detail::commitCrustalAdvectionSubstep(columns, substepFlags, globalActiveLithologyMask, cellChunkSize,
                                              workspace, workQueue);

        // Sparse differentiation pass (ridge basalt, adiabatic decompression melt, subduction recycling,
        // Rayleigh-Taylor delamination, Archean proto-craton nucleation).
        differentiateCrustalColumnsSubstep(
            columns, ridgeRateFactor, subductionRateFactor, workspace.differentiationWorkspace, summary, workQueue,
            compactGeometry.get(), archeanCratonRateFactor, decompressionMeltRateFactor, surfaceResurfacingOut);

        // Subsequent substeps only re-scan lithology fields present on earlier substeps plus volcanic edifices
        // (differentiation can emplace fresh mafic/felsic volcanic edifices, never soil/veg/evaporite/glacial).
        candidateLithologyMask = static_cast<std::uint8_t>(globalActiveLithologyMask | lithologyEdificeBit);
    }
}

void advectAndDifferentiateCrustalColumns(planetColumns::PlanetColumns& columns,
                                          std::span<const double> edgeNormalVelocityMetersPerSecond,
                                          double durationSeconds, std::uint32_t substepCount,
                                          ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                          std::span<const double> edgeRiftOpeningFactor,
                                          ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
    // Thread-local persistent workspace eliminates ~24 MB heap allocation + page-fault churn on every tectonic step.
    thread_local CrustalAdvectionWorkspace reusableWorkspace{};
    advectAndDifferentiateCrustalColumnsWithWorkspace(columns, edgeNormalVelocityMetersPerSecond, durationSeconds,
                                                      substepCount, summary, reusableWorkspace, workQueue,
                                                      edgeRiftOpeningFactor, surfaceResurfacingOut);
}

} // namespace derivean::simulation::columnTectonics
