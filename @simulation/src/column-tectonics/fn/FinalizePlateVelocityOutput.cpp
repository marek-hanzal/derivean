#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void clampAndProjectPlateVelocity(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                  std::size_t adaptiveCellChunkSize, PlateVelocityWorkspace& workspace,
                                  core::WorkQueue* workQueue) {
    // Guard CFL overflow and project into exact area-weighted NNR frame before evaluating Killing-invariant strain.
    const std::uint32_t cellCount = grid.totalCellCount;
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                auto& velocity = workspace.membraneWorkspace.displacementMeters[cellIndex];
                const double speed = core::computeVectorLength(velocity);
                if (speed > maximumNumericalPlateSpeedMetersPerSecond) {
                    velocity = core::scaleVector(velocity, maximumNumericalPlateSpeedMetersPerSecond / speed);
                }
            }
        });
    removeNetRigidRotationOnSphere(grid, grid.cellAreasSquareMeters, workspace.membraneWorkspace.displacementMeters,
                                   false, workQueue);
}

double computeRelativePicardVelocityChange(std::uint32_t cellCount, std::size_t adaptiveCellChunkSize,
                                           std::size_t cellChunkCount, PlateVelocityWorkspace& workspace,
                                           core::WorkQueue* workQueue) {
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localDifferenceSquared = 0.0;
            double localNormSquared = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& current = workspace.membraneWorkspace.displacementMeters[cellIndex];
                const auto& previous = workspace.previousPicardVelocity[cellIndex];
                const auto difference = core::subtractVectors(current, previous);
                localDifferenceSquared += core::computeDotProduct(difference, difference);
                localNormSquared += core::computeDotProduct(current, current);
                workspace.previousPicardVelocity[cellIndex] = current;
            }
            workspace.chunkVelocityDifferenceSquared[chunkIndex] = localDifferenceSquared;
            workspace.chunkVelocityNormSquared[chunkIndex] = localNormSquared;
        });
    double totalVelocityDifferenceSquared = 0.0;
    double totalVelocityNormSquared = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        totalVelocityDifferenceSquared += workspace.chunkVelocityDifferenceSquared[chunkIndex];
        totalVelocityNormSquared += workspace.chunkVelocityNormSquared[chunkIndex];
    }
    return totalVelocityNormSquared > 0.0 ? std::sqrt(totalVelocityDifferenceSquared / totalVelocityNormSquared) : 0.0;
}

void finalizePlateVelocityOutput(const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t adaptiveCellChunkSize,
                                 std::size_t cellChunkCount, std::uint32_t totalSolverIterations,
                                 double finalLinearRelativeResidual, double finalMaximumLogViscosityChange,
                                 double maximumTensileStressPascals, PlateVelocityWorkspace& workspace,
                                 PlateVelocitySolveOutput& output, core::WorkQueue* workQueue) {
    // 4. Gather maximum plate speed and exact per-cell CFL outflow/inflow flux rates in deterministic chunk order.
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    workspace.chunkMaximumSpeed.resize(cellChunkCount);
    workspace.chunkMaximumFluxRate.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumSpeed = 0.0;
            double localMaximumFluxRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double speed =
                    core::computeVectorLength(workspace.membraneWorkspace.displacementMeters[cellIndex]);
                localMaximumSpeed = std::max(localMaximumSpeed, speed);

                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double outflowAreaRate = 0.0;
                double inflowAreaRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedVelocity = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  workspace.edgeNormalVelocityMetersPerSecond[edgeIndex];
                    const double fluxAreaRate = signedVelocity * edgeMetricsPointer[edgeIndex].edgeLengthMeters;
                    if (fluxAreaRate > 0.0) {
                        outflowAreaRate += fluxAreaRate;
                    } else if (fluxAreaRate < 0.0) {
                        inflowAreaRate += -fluxAreaRate;
                    }
                }
                localMaximumFluxRate =
                    std::max(localMaximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
            }
            workspace.chunkMaximumSpeed[chunkIndex] = localMaximumSpeed;
            workspace.chunkMaximumFluxRate[chunkIndex] = localMaximumFluxRate;
        });

    output.solverIterations = totalSolverIterations;
    output.finalLinearRelativeResidual = finalLinearRelativeResidual;
    output.finalMaximumLogViscosityChange = finalMaximumLogViscosityChange;
    output.maximumTensileStressPascals = maximumTensileStressPascals;
    output.maximumPlateSpeedMetersPerSecond = 0.0;
    output.maximumCellFluxRatePerSecond = 0.0;
    output.plateVelocity3dMetersPerSecond.swap(workspace.membraneWorkspace.displacementMeters);
    output.edgeNormalVelocityMetersPerSecond.swap(workspace.edgeNormalVelocityMetersPerSecond);
    output.edgeTectonicStrainRatePerSecond.swap(workspace.edgeStrainRatePerSecond);
    output.edgePlasticStrainRatePerSecond.swap(workspace.edgePlasticStrainRatePerSecond);
    output.edgeYieldFraction.swap(workspace.edgeEffectiveYieldFraction);
    output.edgeRiftOpeningFactor.swap(workspace.edgeRiftOpeningFactor);
    output.edgeEffectiveStressPascals.swap(workspace.edgeEffectiveStressPascals);
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        output.maximumPlateSpeedMetersPerSecond =
            std::max(output.maximumPlateSpeedMetersPerSecond, workspace.chunkMaximumSpeed[chunkIndex]);
        output.maximumCellFluxRatePerSecond =
            std::max(output.maximumCellFluxRatePerSecond, workspace.chunkMaximumFluxRate[chunkIndex]);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
