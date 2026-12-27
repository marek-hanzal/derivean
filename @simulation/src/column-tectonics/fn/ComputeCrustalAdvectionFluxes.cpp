#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-tectonics/fn/MusclCrustalReconstruction.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void prepareCrustalAdvectionEdges(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                  std::span<const double> edgeNormalVelocityMetersPerSecond,
                                  std::span<const double> edgeRiftOpeningFactor, double substepDuration,
                                  std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
                                  core::WorkQueue* workQueue) {
    const std::size_t edgeCount = grid.edges.size();
    // Precompute constant-velocity compact edge advection tables ONCE per step (eliminates 19.7 MB grid.edges scans
    // and repeated rift-retention clamps across all CFL substeps).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double riftRetention = edgeIndex < edgeRiftOpeningFactor.size()
                                                 ? std::clamp(1.0 - edgeRiftOpeningFactor[edgeIndex], 0.0, 1.0)
                                                 : 1.0;
                const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
                if (!(std::abs(normalVelocity) > 0.0)) {
                    workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                        .upwindCellIndex = edge.firstCellIndex,
                        .downwindCellIndex = edge.secondCellIndex,
                        .sweptAreaSquareMeters = 0.0,
                        .riftRetention = riftRetention,
                        .scaledUpwindTangent = core::Vector3Double{},
                        .directionSign = 0,
                    };
                    workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                        .firstCellIndex = edge.firstCellIndex,
                        .secondCellIndex = edge.secondCellIndex,
                        .sweptAreaSquareMeters = 0.0,
                        .downwindLithosphereAreaFactor = 0.0,
                        .riftRetention = riftRetention,
                    };
                    continue;
                }
                const bool forward = normalVelocity >= 0.0;
                const std::uint32_t upwind = forward ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t downwind = forward ? edge.secondCellIndex : edge.firstCellIndex;
                const double sweptArea = std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration;
                const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                const double lithosphereAdvectionFraction = std::min(0.45, sweptArea / upwindArea);
                const auto& outwardTangent = forward ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

                workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                    .upwindCellIndex = upwind,
                    .downwindCellIndex = downwind,
                    .sweptAreaSquareMeters = sweptArea,
                    .riftRetention = riftRetention,
                    .scaledUpwindTangent = core::scaleVector(outwardTangent, edge.centerDistanceMeters),
                    .directionSign = forward ? std::int8_t{1} : std::int8_t{-1},
                };
                workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                    .firstCellIndex = edge.firstCellIndex,
                    .secondCellIndex = edge.secondCellIndex,
                    .sweptAreaSquareMeters = sweptArea,
                    .downwindLithosphereAreaFactor = lithosphereAdvectionFraction * upwindArea,
                    .riftRetention = riftRetention,
                };
            }
        });
}

CrustalAdvectionSubstepFlags computeCrustalAdvectionFluxesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeRiftOpeningFactor, double substepDuration, double gravity, double felsicBuoyancyDensity,
    double felsicPotentialFactor, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue, double elapsedSeconds) {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    // Fused Cell Pass 1: Green-Gauss MUSCL gradients packed into contiguous scalar and gradient records plus
    // Bird lower-crustal spreading column metrics with inline >1 km felsic pre-filter.
    auto* packedScalarsPointer = workspace.cellAdvectionScalars.data();
    auto* packedGradientsPointer = workspace.cellAdvectionGradients.data();
    auto* cellHasActiveSpreadingPointer = workspace.cellHasActiveSpreading.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveOrogen = 0U;
            std::uint8_t localHasSurfaceIron = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                CrustalScalarGradients::computeSingleCellFusedPacked(
                    cellIndex, grid, compactGeometry, columns.basaltThicknessMeters, columns.felsicThicknessMeters,
                    columns.cratonicKeelThicknessMeters, edgeRiftOpeningFactor, columns.lithosphereFabric,
                    columns.brittleDamage, packedScalarsPointer[cellIndex], packedGradientsPointer[cellIndex]);
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                if (columns.surfaceIronMassKilograms[columnIndex] > 0.0) {
                    localHasSurfaceIron = 1U;
                }
                if (packedScalarsPointer[columnIndex].felsicThicknessMeters > 1000.0) {
                    const auto spreadingProperties = computeColumnLowerCrustSpreadingProperties(
                        columns, columnIndex, gravity, felsicBuoyancyDensity, felsicPotentialFactor, elapsedSeconds);
                    workspace.cellDenudationExcessMeters[columnIndex] = spreadingProperties.denudationExcessMeters;
                    workspace.cellDenudationDiffusivitySquareMetersPerSecond[columnIndex] =
                        spreadingProperties.denudationDiffusivitySquareMetersPerSecond;
                    workspace.cellLowerCrustExcessMeters[columnIndex] = spreadingProperties.lowerCrustExcessMeters;
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
                        spreadingProperties.lowerCrustDiffusivitySquareMetersPerSecond;
                    workspace.cellEffectiveExcessOrogenMeters[columnIndex] =
                        spreadingProperties.effectiveExcessOrogenMeters;
                    const bool cellActive = spreadingProperties.totalDiffusivitySquareMetersPerSecond > 0.0;
                    cellHasActiveSpreadingPointer[columnIndex] = cellActive ? 1U : 0U;
                    if (cellActive) {
                        localActiveOrogen = 1U;
                    }
                } else {
                    workspace.cellDenudationExcessMeters[columnIndex] = 0.0;
                    workspace.cellDenudationDiffusivitySquareMetersPerSecond[columnIndex] = 0.0;
                    workspace.cellLowerCrustExcessMeters[columnIndex] = 0.0;
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] = 0.0;
                    workspace.cellEffectiveExcessOrogenMeters[columnIndex] = 0.0;
                    cellHasActiveSpreadingPointer[columnIndex] = 0U;
                }
            }
            workspace.chunkHasActiveOrogen[chunkIndex] = localActiveOrogen;
            workspace.chunkHasSurfaceIron[chunkIndex] = localHasSurfaceIron;
        });

    bool hasAnyActiveOrogen = false;
    for (const std::uint8_t flag : workspace.chunkHasActiveOrogen) {
        if (flag != 0U) {
            hasAnyActiveOrogen = true;
            break;
        }
    }
    bool hasAnySurfaceIron = false;
    for (const std::uint8_t flag : workspace.chunkHasSurfaceIron) {
        if (flag != 0U) {
            hasAnySurfaceIron = true;
            break;
        }
    }

    // Fused Edge Pass 2: Division-free TVD face reconstruction from packed scalars/gradients plus guarded
    // lower-crustal spreading (skips cross-TU call on ~90-95% non-orogenic edges).
    const auto* preparedAdvectionPointer = workspace.preparedAdvectionEdges.data();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const double* surfaceIronPointer = columns.surfaceIronMassKilograms.data();
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& prepared = preparedAdvectionPointer[edgeIndex];
                const std::uint32_t upwind = prepared.upwindCellIndex;
                const std::uint32_t downwind = prepared.downwindCellIndex;
                double rawBasalt = 0.0;
                double rawFelsic = 0.0;
                double rawSurfaceIron = 0.0;
                double rawKeel = 0.0;
                double faceFabric = 0.0;
                double faceDamage = 0.0;
                if (prepared.sweptAreaSquareMeters > 0.0) {
                    const auto& upwindScalars = packedScalarsPointer[upwind];
                    const auto& downwindScalars = packedScalarsPointer[downwind];
                    const auto& upwindGradients = packedGradientsPointer[upwind];
                    const double faceBasalt = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        upwindScalars.basaltThicknessMeters, downwindScalars.basaltThicknessMeters,
                        upwindGradients.basaltGradientPerMeter, prepared.scaledUpwindTangent, false);
                    const double faceFelsic = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        upwindScalars.felsicThicknessMeters, downwindScalars.felsicThicknessMeters,
                        upwindGradients.felsicGradientPerMeter, prepared.scaledUpwindTangent, true);
                    const double faceKeel = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        upwindScalars.cratonicKeelThicknessMeters, downwindScalars.cratonicKeelThicknessMeters,
                        upwindGradients.keelGradientPerMeter, prepared.scaledUpwindTangent, true);
                    faceFabric = CrustalScalarGradients::evaluatePrecomputedSignedTvdFaceValue(
                        upwindScalars.lithosphereFabric, downwindScalars.lithosphereFabric,
                        upwindGradients.fabricGradientPerMeter, prepared.scaledUpwindTangent, false);
                    faceDamage = prepared.riftRetention *
                                 CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                     upwindScalars.brittleDamage, downwindScalars.brittleDamage,
                                     upwindGradients.damageGradientPerMeter, prepared.scaledUpwindTangent, false);
                    rawBasalt = prepared.sweptAreaSquareMeters * faceBasalt * basaltDensity;
                    rawFelsic = prepared.sweptAreaSquareMeters * faceFelsic * felsicDensity;
                    if (hasAnySurfaceIron && surfaceIronPointer[upwind] > 0.0) {
                        const double upwindArea = std::max(cellAreasPointer[upwind], 1.0);
                        rawSurfaceIron = (prepared.sweptAreaSquareMeters / upwindArea) * surfaceIronPointer[upwind];
                    }
                    rawKeel = prepared.sweptAreaSquareMeters * faceKeel;
                }

                const double rawSignedSpread =
                    (hasAnyActiveOrogen &&
                     ((cellHasActiveSpreadingPointer[upwind] | cellHasActiveSpreadingPointer[downwind]) != 0U))
                        ? evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                              columns, edgeMetricsPointer[edgeIndex], workspace.cellDenudationExcessMeters,
                              workspace.cellDenudationDiffusivitySquareMetersPerSecond,
                              workspace.cellLowerCrustExcessMeters,
                              workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, substepDuration, {},
                              &compactGeometry)
                        : 0.0;

                rawTransfersPointer[edgeIndex] = EdgeRawTransferPacket{
                    .rawBasaltMassKilograms = rawBasalt,
                    .rawFelsicMassKilograms = rawFelsic,
                    .rawSurfaceIronMassKilograms = rawSurfaceIron,
                    .rawKeelVolumeCubicMeters = rawKeel,
                    .rawSignedSpreadMassKilograms = rawSignedSpread,
                    .faceFabric = faceFabric,
                    .faceDamage = faceDamage,
                    .directionSign = prepared.directionSign,
                };
            }
        });
    return CrustalAdvectionSubstepFlags{
        .hasAnyActiveOrogen = hasAnyActiveOrogen,
        .hasAnySurfaceIron = hasAnySurfaceIron,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
