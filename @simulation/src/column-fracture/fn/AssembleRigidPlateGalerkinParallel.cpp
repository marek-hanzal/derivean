#include "column-fracture/fn/AssembleRigidPlateGalerkinSystem.hpp"

#include "column-fracture/fn/RigidPlateGalerkinCoupling.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {

void assembleRigidPlateGalerkinChunkedParallel(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               const double* basalStiffnessData, const double* edgeSpringData,
                                               const std::int32_t* plateIndexData, RigidPlateCoarseSpace& coarseSpace,
                                               std::uint32_t selectedCount, std::size_t dimension,
                                               core::WorkQueue* workQueue,
                                               std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t matrixEntries = dimension * dimension;
    const auto* directionsData = grid.cellDirections.data();
    const auto* edgesData = grid.edges.data();
    const bool hasCompactPairs = (compactEdgeCellPairs.size() == edgeCount);
    const auto* compactPairsData = hasCompactPairs ? compactEdgeCellPairs.data() : nullptr;
    double* galerkinMatrixData = coarseSpace.scratchGalerkinMatrix.data();

    constexpr std::size_t basalChunkSize = 4096U;
    const std::size_t basalChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, basalChunkSize);
    const std::size_t basalBlockDoublesPerChunk = static_cast<std::size_t>(selectedCount) * 9U;
    auto& chunkBasalBlocks = coarseSpace.scratchChunkBasalBlocks;
    chunkBasalBlocks.resize(basalChunkCount * basalBlockDoublesPerChunk);
    double* chunkBasalData = chunkBasalBlocks.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, basalChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            double* localBlocks = chunkBasalData + chunkIndex * basalBlockDoublesPerChunk;
            std::fill(localBlocks, localBlocks + basalBlockDoublesPerChunk, 0.0);
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::int32_t plateIndex = plateIndexData[cellIndex];
                if (plateIndex < 0) {
                    continue;
                }
                const double basalStiffness = basalStiffnessData[cellIndex];
                if (!(basalStiffness > 0.0)) {
                    continue;
                }
                const auto& normal = directionsData[cellIndex];
                double* block = localBlocks + static_cast<std::size_t>(plateIndex) * 9U;
                const double normalX = normal.coordinateX;
                const double normalY = normal.coordinateY;
                const double normalZ = normal.coordinateZ;
                block[0U] += basalStiffness * (1.0 - normalX * normalX);
                block[1U] += basalStiffness * (-normalX * normalY);
                block[2U] += basalStiffness * (-normalX * normalZ);
                block[3U] += basalStiffness * (-normalY * normalX);
                block[4U] += basalStiffness * (1.0 - normalY * normalY);
                block[5U] += basalStiffness * (-normalY * normalZ);
                block[6U] += basalStiffness * (-normalZ * normalX);
                block[7U] += basalStiffness * (-normalZ * normalY);
                block[8U] += basalStiffness * (1.0 - normalZ * normalZ);
            }
        });
    for (std::size_t chunkIndex = 0U; chunkIndex < basalChunkCount; ++chunkIndex) {
        const double* localBlocks = chunkBasalData + chunkIndex * basalBlockDoublesPerChunk;
        for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
            const double* block = localBlocks + static_cast<std::size_t>(plateIndex) * 9U;
            const std::size_t blockOffset = static_cast<std::size_t>(plateIndex) * 3U;
            for (std::size_t row = 0U; row < 3U; ++row) {
                double* destinationRow = galerkinMatrixData + (blockOffset + row) * dimension + blockOffset;
                destinationRow[0U] += block[row * 3U + 0U];
                destinationRow[1U] += block[row * 3U + 1U];
                destinationRow[2U] += block[row * 3U + 2U];
            }
        }
    }

    constexpr std::size_t edgeGalerkinChunkSize = 12288U;
    const std::size_t edgeGalerkinChunks =
        planetColumns::computeDeterministicChunkCount(edgeCount, edgeGalerkinChunkSize);
    auto& chunkGalerkinMatrices = coarseSpace.scratchChunkGalerkinMatrices;
    chunkGalerkinMatrices.resize(edgeGalerkinChunks * matrixEntries);
    double* chunkMatricesData = chunkGalerkinMatrices.data();

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeGalerkinChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            double* localMatrix = chunkMatricesData + chunkIndex * matrixEntries;
            std::fill(localMatrix, localMatrix + matrixEntries, 0.0);
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const std::uint32_t firstCell =
                    hasCompactPairs ? compactPairsData[edgeIndex][0U] : edgesData[edgeIndex].firstCellIndex;
                const std::uint32_t secondCell =
                    hasCompactPairs ? compactPairsData[edgeIndex][1U] : edgesData[edgeIndex].secondCellIndex;
                const std::int32_t firstPlate = plateIndexData[firstCell];
                const std::int32_t secondPlate = plateIndexData[secondCell];
                if (firstPlate == secondPlate) {
                    continue; // Exact Killing invariance: rigid rotation produces zero interior spring strain.
                }
                const double springStiffness = edgeSpringData[edgeIndex];
                if (!(springStiffness > 0.0)) {
                    continue;
                }
                detail::accumulateCrossPlateEdgeCoupling(edgesData[edgeIndex], firstCell, secondCell, firstPlate,
                                                         secondPlate, springStiffness, directionsData, localMatrix,
                                                         dimension);
            }
        });
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeGalerkinChunks; ++chunkIndex) {
        const double* localMatrix = chunkMatricesData + chunkIndex * matrixEntries;
        for (std::size_t entry = 0U; entry < matrixEntries; ++entry) {
            galerkinMatrixData[entry] += localMatrix[entry];
        }
    }
}

} // namespace derivean::simulation::columnFracture
