#include "column-fracture/fn/AssembleRigidPlateGalerkinSystem.hpp"

#include "column-fracture/fn/RigidPlateGalerkinCoupling.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {

void assembleAndFactorRigidPlateGalerkinSystem(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                               std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                               RigidPlateCoarseSpace& coarseSpace, std::uint32_t selectedCount,
                                               std::size_t chunkCount, core::WorkQueue* workQueue,
                                               std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t dimension = static_cast<std::size_t>(selectedCount) * 3U;
    coarseSpace.scratchGalerkinMatrix.assign(dimension * dimension, 0.0);

    const std::int32_t* plateIndexData = coarseSpace.cellPlateIndices.data();
    const double* basalStiffnessData = cellBasalStiffnessNewtonsPerMeter.data();
    const double* edgeSpringData = edgeSpringStiffnessNewtonsPerMeter.data();
    const auto* directionsData = grid.cellDirections.data();
    const auto* edgesData = grid.edges.data();
    double* galerkinMatrixData = coarseSpace.scratchGalerkinMatrix.data();

    const bool useChunkedParallelGalerkin = (cellCount >= 8192U && dimension <= 96U);
    if (useChunkedParallelGalerkin) {
        assembleRigidPlateGalerkinChunkedParallel(grid, basalStiffnessData, edgeSpringData, plateIndexData, coarseSpace,
                                                  selectedCount, dimension, workQueue, compactEdgeCellPairs);
    } else {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const std::int32_t plateIndex = plateIndexData[cellIndex];
            if (plateIndex < 0) {
                continue;
            }
            const double basalStiffness = basalStiffnessData[cellIndex];
            if (!(basalStiffness > 0.0)) {
                continue;
            }
            const auto& normal = directionsData[cellIndex];
            const std::size_t blockOffset = static_cast<std::size_t>(plateIndex) * 3U;
            const double normalComponents[3] = {normal.coordinateX, normal.coordinateY, normal.coordinateZ};
            for (std::size_t row = 0U; row < 3U; ++row) {
                for (std::size_t column = 0U; column < 3U; ++column) {
                    const double projection =
                        (row == column ? 1.0 : 0.0) - normalComponents[row] * normalComponents[column];
                    galerkinMatrixData[(blockOffset + row) * dimension + (blockOffset + column)] +=
                        basalStiffness * projection;
                }
            }
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = edgesData[edgeIndex];
            const std::int32_t firstPlate = plateIndexData[edge.firstCellIndex];
            const std::int32_t secondPlate = plateIndexData[edge.secondCellIndex];
            if (firstPlate == secondPlate) {
                continue; // Exact Killing invariance: rigid rotation produces identically zero interior spring strain.
            }
            const double springStiffness = edgeSpringData[edgeIndex];
            if (!(springStiffness > 0.0)) {
                continue;
            }
            detail::accumulateCrossPlateEdgeCoupling(edge, edge.firstCellIndex, edge.secondCellIndex, firstPlate,
                                                     secondPlate, springStiffness, directionsData, galerkinMatrixData,
                                                     dimension);
        }
    }

    double maximumDiagonal = 0.0;
    for (std::size_t index = 0U; index < dimension; ++index) {
        maximumDiagonal = std::max(maximumDiagonal, galerkinMatrixData[index * dimension + index]);
    }
    if (!(maximumDiagonal > 1.0e-30)) {
        return;
    }

    // Small Tikhonov regularization guarantees strict SPD even on near-collinear narrow sliver plates while preserving
    // exact PCG convergence to the unperturbed fine-grid operator A.
    const double diagonalFloor = 1.0e-11 * maximumDiagonal;
    const std::size_t packedLowerEntries = (dimension * (dimension + 1U)) / 2U;
    coarseSpace.scratchPackedLowerTriangle.resize(packedLowerEntries);
    double* packedLowerData = coarseSpace.scratchPackedLowerTriangle.data();
    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t packedRowOffset = (row * (row + 1U)) / 2U;
        const double* sourceRow = galerkinMatrixData + row * dimension;
        for (std::size_t column = 0U; column < row; ++column) {
            packedLowerData[packedRowOffset + column] = sourceRow[column];
        }
        packedLowerData[packedRowOffset + row] = sourceRow[row] + diagonalFloor;
    }

    if (!sphericalMultigrid::factorDenseSymmetricPositiveDefinite(dimension, coarseSpace.scratchPackedLowerTriangle,
                                                                  coarseSpace.choleskyFactor)) {
        return;
    }

    coarseSpace.plateCount = selectedCount;
    coarseSpace.chunkPlateTorqueBuffer.assign(chunkCount * dimension, 0.0);
    coarseSpace.coarseRightHandSide.assign(dimension, 0.0);
    coarseSpace.coarseReductionCompensation.assign(dimension, 0.0);
    coarseSpace.coarseEulerVector.assign(dimension, 0.0);
    coarseSpace.isValid = true;
}

} // namespace derivean::simulation::columnFracture
