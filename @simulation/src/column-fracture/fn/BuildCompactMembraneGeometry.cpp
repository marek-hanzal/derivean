#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::simulation::columnFracture {

std::shared_ptr<const CompactMembraneGeometry> acquireCompactMembraneGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<CompactMembraneGeometry>(grid, [&]() {
        auto geometry = std::make_shared<CompactMembraneGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t linkCount = static_cast<std::size_t>(cellCount) * 6U;
        geometry->staticLinks.resize(linkCount);
        geometry->neighborIndices.assign(linkCount, 0U);
        geometry->selfEdgeLevers.assign(linkCount, core::Vector3Double{});
        geometry->neighborEdgeLevers.assign(linkCount, core::Vector3Double{});
        geometry->edgeCellPairs.resize(grid.edges.size());
        geometry->coarseTangentFrames.resize(cellCount);
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            geometry->edgeCellPairs[edgeIndex] = {grid.edges[edgeIndex].firstCellIndex,
                                                  grid.edges[edgeIndex].secondCellIndex};
        }
        geometry->csrRowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
        geometry->csrNeighborCells.reserve(linkCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& selfEast = grid.cellEastTangents[cellIndex];
            const auto& selfNorth = grid.cellNorthTangents[cellIndex];
            geometry->coarseTangentFrames[cellIndex] = CompactCoarseTangentFrame{
                .eastX = static_cast<float>(selfEast.coordinateX),
                .eastY = static_cast<float>(selfEast.coordinateY),
                .eastZ = static_cast<float>(selfEast.coordinateZ),
                .northX = static_cast<float>(selfNorth.coordinateX),
                .northY = static_cast<float>(selfNorth.coordinateY),
                .northZ = static_cast<float>(selfNorth.coordinateZ),
            };
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            geometry->csrRowOffsets[cellIndex] = geometry->csrNeighborCells.size();
            for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                if (slot >= neighborCount) {
                    // Pad slot 5 on the 12 icosahedral pentagons to self with zero weights for branchless 6-slot SpMV.
                    geometry->neighborIndices[baseSlot + slot] = cellIndex;
                    geometry->staticLinks[baseSlot + slot] = StaticTangentMembraneLink{
                        .neighborCellIndex = cellIndex,
                        .edgeIndex = 0U,
                        .tangentSelfEast = 0.0,
                        .tangentSelfNorth = 0.0,
                        .tangentNeighborEast = 0.0,
                        .tangentNeighborNorth = 0.0,
                    };
                    continue;
                }
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& tangentSelf = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const auto& tangentNeighbor = isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;
                const auto& neighborEast = grid.cellEastTangents[neighborIndex];
                const auto& neighborNorth = grid.cellNorthTangents[neighborIndex];

                geometry->neighborIndices[baseSlot + slot] = neighborIndex;
                geometry->selfEdgeLevers[baseSlot + slot] =
                    core::computeCrossProduct(grid.cellDirections[cellIndex], tangentSelf);
                geometry->neighborEdgeLevers[baseSlot + slot] =
                    core::computeCrossProduct(grid.cellDirections[neighborIndex], tangentNeighbor);
                geometry->csrNeighborCells.push_back(neighborIndex);
                geometry->staticLinks[baseSlot + slot] = StaticTangentMembraneLink{
                    .neighborCellIndex = neighborIndex,
                    .edgeIndex = edgeIndex,
                    .tangentSelfEast = core::computeDotProduct(tangentSelf, selfEast),
                    .tangentSelfNorth = core::computeDotProduct(tangentSelf, selfNorth),
                    .tangentNeighborEast = core::computeDotProduct(tangentNeighbor, neighborEast),
                    .tangentNeighborNorth = core::computeDotProduct(tangentNeighbor, neighborNorth),
                };
            }
        }
        geometry->csrRowOffsets[cellCount] = geometry->csrNeighborCells.size();

        return geometry;
    });
}

void MembraneSolverWorkspace::ensureGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid) {
    geometry = acquireCompactMembraneGeometry(grid);
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t linkCount = static_cast<std::size_t>(cellCount) * 6U;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    // displacementMeters may be swapped with an external output buffer of a different grid size
    // (FinalizePlateVelocityOutput.cpp), so guard it independently from the internal solver buffers.
    if (displacementMeters.size() != cellCount) {
        displacementMeters.resize(cellCount);
    }
    if (rightHandSideNewtons.size() != cellCount || activeLinks.size() != linkCount) {
        rightHandSideNewtons.resize(cellCount);
        solution.resize(cellCount);
        residual.resize(cellCount);
        preconditioned.resize(cellCount);
        search.resize(cellCount);
        action.resize(cellCount);
        diagonalBlocks.resize(cellCount);
        inverseBlocks.resize(cellCount);
        activeLinks.resize(linkCount);
    }
    if (chunkResidualSums.size() != chunkCount) {
        chunkResidualSums.resize(chunkCount);
        chunkRhoSums.resize(chunkCount);
        chunkMaximumAbsoluteResidual.resize(chunkCount);
    }
}

void MembraneSolverWorkspace::initializeGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid) {
    geometry = acquireCompactMembraneGeometry(grid);
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    displacementMeters.assign(cellCount, core::Vector3Double{});
    rightHandSideNewtons.assign(cellCount, core::Vector3Double{});
    solution.assign(cellCount, TangentVector2D{});
    residual.assign(cellCount, TangentVector2D{});
    preconditioned.assign(cellCount, TangentVector2D{});
    search.assign(cellCount, TangentVector2D{});
    action.assign(cellCount, TangentVector2D{});
    diagonalBlocks.assign(cellCount, SymmetricBlock2x2{});
    inverseBlocks.assign(cellCount, SymmetricBlock2x2{});
    activeLinks.assign(static_cast<std::size_t>(cellCount) * 6U, ActiveTangentMembraneLink{});
    chunkResidualSums.assign(chunkCount, 0.0);
    chunkRhoSums.assign(chunkCount, 0.0);
    chunkMaximumAbsoluteResidual.assign(chunkCount, 0.0);
    hasValidMultigridHierarchy = false;
    coarseSpace.reset();
    rigidPlateMultigridHierarchy.reset();
    useRigidPlateMultigrid = false;
}

} // namespace derivean::simulation::columnFracture
