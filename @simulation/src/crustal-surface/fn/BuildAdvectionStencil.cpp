#include "crustal-surface/fn/BuildAdvectionStencil.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

PrecomputedAdvectionStencil buildPrecomputedAdvectionStencil(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                             double planetRadiusMeters,
                                                             std::span<const double> edgeNormalSpeedsMetersPerSecond,
                                                             double substepDurationSeconds,
                                                             core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const std::size_t cellSlotCount = static_cast<std::size_t>(cellCount) * maximumAdvectionNeighborsPerCell;

    PrecomputedAdvectionStencil stencil{
        .cellAreaSquareMeters = std::vector<double>(cellCount, 0.0),
        .inverseCellAreaPerSquareMeter = std::vector<double>(cellCount, 0.0),
        .gradientNeighborCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .gradientNeighborTerms = std::vector<GradientNeighborTerm>(cellSlotCount),
        .edgeDonorCells = std::vector<std::uint32_t>(edgeCount, 0U),
        .edgeReceiverCells = std::vector<std::uint32_t>(edgeCount, 0U),
        .edgeFlowAreaSquareMeters = std::vector<double>(edgeCount, 0.0),
        .edgeSafeFlowAreaSquareMeters = std::vector<double>(edgeCount, 0.0),
        .edgeCharacteristicFactors = std::vector<double>(edgeCount, 1.0),
        .edgeDonorToReceiverEastMeters = std::vector<double>(edgeCount, 0.0),
        .edgeDonorToReceiverNorthMeters = std::vector<double>(edgeCount, 0.0),
        .edgeReceiverToDonorEastMeters = std::vector<double>(edgeCount, 0.0),
        .edgeReceiverToDonorNorthMeters = std::vector<double>(edgeCount, 0.0),
        .outgoingCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .outgoingEdges = std::vector<std::uint32_t>(cellSlotCount, 0U),
        .incomingCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .incomingEdges = std::vector<std::uint32_t>(cellSlotCount, 0U),
        .donorOutflowClippedCellCount = 0U,
    };

    // Pass 1: precompute Voronoi Green-Gauss tangent gradient weights and per-cell oriented edge tables.
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCellIndex = static_cast<std::uint32_t>(cellIndex);
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[currentCellIndex];
                const double inverseCellArea = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;
                stencil.cellAreaSquareMeters[currentCellIndex] = cellArea;
                stencil.inverseCellAreaPerSquareMeter[currentCellIndex] = inverseCellArea;

                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCellIndex],
                                           static_cast<std::uint8_t>(maximumAdvectionNeighborsPerCell));
                const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                const auto& eastTangent = surfaceGrid.cellEastTangents[currentCellIndex];
                const auto& northTangent = surfaceGrid.cellNorthTangents[currentCellIndex];

                std::uint8_t outgoingCount = 0U;
                std::uint8_t incomingCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCellIndex][slot];
                    const std::int8_t edgeSign = surfaceGrid.cellIncidentEdgeSigns[currentCellIndex][slot];
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t neighborCell =
                        (edge.firstCellIndex == currentCellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    const core::Vector3Double& outwardTangent =
                        (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const double edgeLengthMeters = planetRadiusMeters * edge.edgeArcRadians;
                    const double halfLengthOverArea = 0.5 * edgeLengthMeters * inverseCellArea;
                    stencil.gradientNeighborTerms[baseSlot + slot] = GradientNeighborTerm{
                        .neighborCellIndex = neighborCell,
                        .weightEastPerMeter = halfLengthOverArea * core::computeDotProduct(outwardTangent, eastTangent),
                        .weightNorthPerMeter =
                            halfLengthOverArea * core::computeDotProduct(outwardTangent, northTangent),
                    };

                    const double outwardSpeed =
                        static_cast<double>(edgeSign) * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        stencil.outgoingEdges[baseSlot + outgoingCount++] = edgeIndex;
                    } else if (outwardSpeed < 0.0) {
                        stencil.incomingEdges[baseSlot + incomingCount++] = edgeIndex;
                    }
                }
                stencil.gradientNeighborCounts[currentCellIndex] = neighborCount;
                stencil.outgoingCounts[currentCellIndex] = outgoingCount;
                stencil.incomingCounts[currentCellIndex] = incomingCount;
            }
        });

    // Pass 2: precompute oriented donor->receiver and parallel-transported receiver->donor tangent geometry.
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double speed = edgeNormalSpeedsMetersPerSecond[edgeIndex];
                if (speed == 0.0) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const bool firstIsDonor = speed > 0.0;
                const std::uint32_t donorCell = firstIsDonor ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t receiverCell = firstIsDonor ? edge.secondCellIndex : edge.firstCellIndex;
                const core::Vector3Double& outwardFromDonor =
                    firstIsDonor ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const core::Vector3Double& outwardFromReceiver =
                    firstIsDonor ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;
                const double positiveSpeed = std::abs(speed);
                const double edgeLengthMeters = planetRadiusMeters * edge.edgeArcRadians;
                const double centerArcRadians =
                    edge.centerArcRadians > 0.0
                        ? edge.centerArcRadians
                        : std::acos(std::clamp(core::computeDotProduct(surfaceGrid.cellDirections[donorCell],
                                                                       surfaceGrid.cellDirections[receiverCell]),
                                               -1.0, 1.0));
                const double centerDistanceMeters = std::max(planetRadiusMeters * centerArcRadians, 1.0);
                const double edgeCourant =
                    std::clamp((positiveSpeed * substepDurationSeconds) / centerDistanceMeters, 0.0, 1.0);

                stencil.edgeDonorCells[edgeIndex] = donorCell;
                stencil.edgeReceiverCells[edgeIndex] = receiverCell;
                stencil.edgeFlowAreaSquareMeters[edgeIndex] = positiveSpeed * edgeLengthMeters * substepDurationSeconds;
                stencil.edgeCharacteristicFactors[edgeIndex] = 1.0 - edgeCourant;
                stencil.edgeDonorToReceiverEastMeters[edgeIndex] =
                    centerDistanceMeters *
                    core::computeDotProduct(outwardFromDonor, surfaceGrid.cellEastTangents[donorCell]);
                stencil.edgeDonorToReceiverNorthMeters[edgeIndex] =
                    centerDistanceMeters *
                    core::computeDotProduct(outwardFromDonor, surfaceGrid.cellNorthTangents[donorCell]);
                stencil.edgeReceiverToDonorEastMeters[edgeIndex] =
                    centerDistanceMeters *
                    core::computeDotProduct(outwardFromReceiver, surfaceGrid.cellEastTangents[receiverCell]);
                stencil.edgeReceiverToDonorNorthMeters[edgeIndex] =
                    centerDistanceMeters *
                    core::computeDotProduct(outwardFromReceiver, surfaceGrid.cellNorthTangents[receiverCell]);
            }
        });

    // Pass 3: compute strict donor positivity scale (1.0 whenever outflow Courant <= 1.0; only scales if substep cap
    // saturates above unity Courant, eliminating any artificial 0.95 outflow choke under normal CFL < 0.5).
    const std::size_t cellChunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + stratigraphyAdvectionChunkSize - 1U) /
                                      stratigraphyAdvectionChunkSize);
    std::vector<double> cellSafeOutflowScales(cellCount, 1.0);
    std::vector<std::uint32_t> chunkClippedCounts(cellChunkCount, 0U);
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            std::uint32_t localClippedCount = 0U;
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                if (outgoingCount == 0U) {
                    continue;
                }
                const std::uint32_t* outgoing =
                    stencil.outgoingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                double totalOutflowArea = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    totalOutflowArea += stencil.edgeFlowAreaSquareMeters[outgoing[slot]];
                }
                const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
                if (totalOutflowArea > cellArea && totalOutflowArea > 0.0) {
                    cellSafeOutflowScales[cellIndex] = cellArea / totalOutflowArea;
                    ++localClippedCount;
                }
            }
            chunkClippedCounts[chunkIndex] = localClippedCount;
        });
    for (std::uint32_t clippedCount : chunkClippedCounts) {
        stencil.donorOutflowClippedCellCount += clippedCount;
    }

    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double rawFlowArea = stencil.edgeFlowAreaSquareMeters[edgeIndex];
                if (rawFlowArea > 0.0) {
                    stencil.edgeSafeFlowAreaSquareMeters[edgeIndex] =
                        cellSafeOutflowScales[stencil.edgeDonorCells[edgeIndex]] * rawFlowArea;
                }
            }
        });

    return stencil;
}

} // namespace derivean::simulation::crustalSurface
