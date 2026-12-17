#include "thermal-evolution/fn/BuildConductanceNetwork.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/ThermalCellDispatch.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {

void populateCompressedSparseAdjacency(ConductanceNetwork& network, core::WorkQueue* workQueue) {
    const std::size_t totalCells = network.cellCount;
    std::vector<std::size_t> degrees(totalCells, 0U);
    for (const auto& edge : network.edges) {
        ++degrees[edge.firstCellIndex];
        ++degrees[edge.secondCellIndex];
    }

    network.rowOffsets.assign(totalCells + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        network.rowOffsets[cellIndex + 1U] = network.rowOffsets[cellIndex] + degrees[cellIndex];
    }

    const std::size_t totalEntries = network.rowOffsets.back();
    network.neighborCells.resize(totalEntries, 0U);
    network.neighborConductancesWattsPerKelvin.resize(totalEntries, 0.0);
    std::vector<std::size_t> writeCursor = network.rowOffsets;

    for (const auto& edge : network.edges) {
        const std::size_t firstSlot = writeCursor[edge.firstCellIndex]++;
        network.neighborCells[firstSlot] = edge.secondCellIndex;
        network.neighborConductancesWattsPerKelvin[firstSlot] = edge.conductanceWattsPerKelvin;

        const std::size_t secondSlot = writeCursor[edge.secondCellIndex]++;
        network.neighborCells[secondSlot] = edge.firstCellIndex;
        network.neighborConductancesWattsPerKelvin[secondSlot] = edge.conductanceWattsPerKelvin;
    }

    // Order each row strictly by ascending neighbor index so SpMV summation order is canonical.
    network.diagonalConductanceSumsWattsPerKelvin.assign(totalCells, 0.0);
    dispatchThermalCellRanges(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const std::size_t begin = network.rowOffsets[cellIndex];
            const std::size_t end = network.rowOffsets[cellIndex + 1U];
            for (std::size_t cursor = begin + 1U; cursor < end; ++cursor) {
                const std::uint32_t keyNeighbor = network.neighborCells[cursor];
                const double keyConductance = network.neighborConductancesWattsPerKelvin[cursor];
                std::size_t position = cursor;
                while (position > begin && network.neighborCells[position - 1U] > keyNeighbor) {
                    network.neighborCells[position] = network.neighborCells[position - 1U];
                    network.neighborConductancesWattsPerKelvin[position] =
                        network.neighborConductancesWattsPerKelvin[position - 1U];
                    --position;
                }
                network.neighborCells[position] = keyNeighbor;
                network.neighborConductancesWattsPerKelvin[position] = keyConductance;
            }
            world::CompensatedSum diagonalSum{};
            for (std::size_t entry = begin; entry < end; ++entry) {
                world::accumulate(diagonalSum, network.neighborConductancesWattsPerKelvin[entry]);
            }
            network.diagonalConductanceSumsWattsPerKelvin[cellIndex] = world::combined(diagonalSum);
        }
    });
}

} // namespace

double computePairConductanceWattsPerKelvin(double faceAreaSquareMeters, double firstDistanceMeters,
                                            double firstConductivityWattsPerMeterKelvin, double secondDistanceMeters,
                                            double secondConductivityWattsPerMeterKelvin) noexcept {
    if (!(faceAreaSquareMeters > 0.0) || !(firstDistanceMeters > 0.0) || !(secondDistanceMeters > 0.0) ||
        !(firstConductivityWattsPerMeterKelvin > 0.0) || !(secondConductivityWattsPerMeterKelvin > 0.0)) {
        return 0.0;
    }
    const double denominator = firstDistanceMeters * secondConductivityWattsPerMeterKelvin +
                               secondDistanceMeters * firstConductivityWattsPerMeterKelvin;
    if (!(denominator > 0.0) || !std::isfinite(denominator)) {
        return 0.0;
    }
    return (faceAreaSquareMeters * firstConductivityWattsPerMeterKelvin * secondConductivityWattsPerMeterKelvin) /
           denominator;
}

std::expected<ConductanceNetwork, std::string> buildConductanceNetwork(
    const world::MaterialFields& fields, std::span<const CellThermalProperties> cellProperties,
    core::WorkQueue* workQueue, std::span<const double> columnContinentalBlanketingResistanceMeters) {
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U ||
        totalCells != world::totalColumnCellCount(fields.grid->totalCellCount, fields.radialLayerCount) ||
        cellProperties.size() != totalCells) {
        return std::unexpected("Conductance network requires consistent Voronoi column material fields");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    std::vector<double> centroidRadiiMeters(totalCells, 0.0);
    dispatchThermalCellRanges(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = std::max<std::size_t>(1U, beginCell); cellIndex < endCell; ++cellIndex) {
            centroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[cellIndex],
                                                                                   fields.outerRadiusMeters[cellIndex]);
        }
    });

    ConductanceNetwork network{};
    network.cellCount = totalCells;
    network.subdivisionLevel = grid.subdivisionLevel;
    network.columnCount = columnCount;
    network.radialLayerCount = radialLayerCount;
    const std::size_t estimatedEdges = static_cast<std::size_t>(columnCount) * radialLayerCount +
                                       grid.edges.size() * (static_cast<std::size_t>(radialLayerCount) + 2U);
    network.edges.reserve(estimatedEdges);

    const double coreRadiusMeters = fields.coreInnerRadiusMeters;
    // Effective radial conduction length inside the central core sphere (cell 0, radius r_core):
    // 0.5 * r_core sits midway between the center-to-boundary distance (r_core) and the conical
    // sector volume-centroid distance (0.25 * r_core) and matches steady spherical heat-loss scaling.
    const double coreConductionDistanceMeters = 0.5 * coreRadiusMeters;
    const double coreConductivity = cellProperties[0].thermalConductivityWattsPerMeterKelvin;

    // 1. Central core (cell 0) <-> innermost layer (layer 0) of every column.
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t innerCellIndex = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
        const double faceArea =
            world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], coreRadiusMeters);
        const double layerDistance = centroidRadiiMeters[innerCellIndex] - coreRadiusMeters;
        const double conductance = computePairConductanceWattsPerKelvin(
            faceArea, coreConductionDistanceMeters, coreConductivity, layerDistance,
            cellProperties[innerCellIndex].thermalConductivityWattsPerMeterKelvin);
        if (conductance > 0.0) {
            network.edges.push_back(ConductanceEdge{0U, innerCellIndex, conductance});
        }
    }

    // 2. Radial neighbor pairs (column, layer) <-> (column, layer + 1).
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
            const std::uint32_t lowerCellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const std::uint32_t upperCellIndex = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
            const double sharedFaceRadius = fields.outerRadiusMeters[lowerCellIndex];
            const double faceArea = world::radialFaceAreaSquareMeters(solidAngle, sharedFaceRadius);
            const double lowerDistance = sharedFaceRadius - centroidRadiiMeters[lowerCellIndex];
            double upperDistance = centroidRadiiMeters[upperCellIndex] - sharedFaceRadius;
            // Continental tectosphere keel thermal blanketing across the upper-mantle/lid interface (Gurnis 1988;
            // Coltice et al. 2007; Lenardic et al. 2011; Jaupart & Mareschal 2011): traps mantle heat beneath parked
            // continents so sub-continental downwellings invert into rifting plumes while keeping shallow crustal K-1
            // cold and solid; symmetric conductance preserves exact energy conservation.
            if (layerIndex + 2U == radialLayerCount &&
                columnIndex < columnContinentalBlanketingResistanceMeters.size()) {
                upperDistance += std::max(columnContinentalBlanketingResistanceMeters[columnIndex], 0.0);
            }
            const double conductance = computePairConductanceWattsPerKelvin(
                faceArea, lowerDistance, cellProperties[lowerCellIndex].thermalConductivityWattsPerMeterKelvin,
                upperDistance, cellProperties[upperCellIndex].thermalConductivityWattsPerMeterKelvin);
            if (conductance > 0.0) {
                network.edges.push_back(ConductanceEdge{lowerCellIndex, upperCellIndex, conductance});
            }
        }
    }

    // 3. Lateral Voronoi neighbor overlapping layer pairs via O(K) monotone two-pointer sweep.
    const auto buildLateralRange = [&](std::size_t beginEdge, std::size_t endEdge,
                                       std::vector<ConductanceEdge>& targetEdges) {
        for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
            const auto& voronoiEdge = grid.edges[edgeIndex];
            const std::uint32_t firstColumn = voronoiEdge.firstCellIndex;
            const std::uint32_t secondColumn = voronoiEdge.secondCellIndex;
            const double centerArcRadians =
                voronoiEdge.centerArcRadians > 0.0
                    ? voronoiEdge.centerArcRadians
                    : std::acos(std::clamp(
                          core::computeDotProduct(grid.cellDirections[firstColumn], grid.cellDirections[secondColumn]),
                          -1.0, 1.0));
            std::uint32_t firstLayer = 0U;
            std::uint32_t secondLayer = 0U;
            while (firstLayer < radialLayerCount && secondLayer < radialLayerCount) {
                const std::uint32_t firstCell = world::columnCellIndex(firstColumn, firstLayer, radialLayerCount);
                const std::uint32_t secondCell = world::columnCellIndex(secondColumn, secondLayer, radialLayerCount);
                const double firstInner = fields.innerRadiusMeters[firstCell];
                const double firstOuter = fields.outerRadiusMeters[firstCell];
                const double secondInner = fields.innerRadiusMeters[secondCell];
                const double secondOuter = fields.outerRadiusMeters[secondCell];

                const double overlapLower = std::max(firstInner, secondInner);
                const double overlapUpper = std::min(firstOuter, secondOuter);
                if (overlapUpper > overlapLower) {
                    const double faceArea = world::lateralFaceAreaSquareMeters(voronoiEdge.edgeArcRadians, firstInner,
                                                                               firstOuter, secondInner, secondOuter);
                    const double midpointRadius = 0.5 * (overlapLower + overlapUpper);
                    const double halfDistance = 0.5 * midpointRadius * centerArcRadians;
                    const double conductance = computePairConductanceWattsPerKelvin(
                        faceArea, halfDistance, cellProperties[firstCell].thermalConductivityWattsPerMeterKelvin,
                        halfDistance, cellProperties[secondCell].thermalConductivityWattsPerMeterKelvin);
                    if (conductance > 0.0) {
                        const std::uint32_t lowCell = std::min(firstCell, secondCell);
                        const std::uint32_t highCell = std::max(firstCell, secondCell);
                        targetEdges.push_back(ConductanceEdge{lowCell, highCell, conductance});
                    }
                }

                if (firstOuter < secondOuter) {
                    ++firstLayer;
                } else if (secondOuter < firstOuter) {
                    ++secondLayer;
                } else {
                    ++firstLayer;
                    ++secondLayer;
                }
            }
        }
    };

    constexpr std::size_t edgeChunkSize = 1024U;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t edgeChunkCount = (edgeCount + edgeChunkSize - 1U) / edgeChunkSize;
    if (workQueue != nullptr && edgeChunkCount >= 2U) {
        std::vector<std::vector<ConductanceEdge>> chunkEdges(edgeChunkCount);
        workQueue->runBatch(edgeChunkCount, [&](std::size_t chunkIndex) {
            const std::size_t beginEdge = chunkIndex * edgeChunkSize;
            const std::size_t endEdge = std::min(beginEdge + edgeChunkSize, edgeCount);
            chunkEdges[chunkIndex].reserve((endEdge - beginEdge) * (static_cast<std::size_t>(radialLayerCount) + 1U));
            buildLateralRange(beginEdge, endEdge, chunkEdges[chunkIndex]);
        });
        for (const auto& chunk : chunkEdges) {
            network.edges.insert(network.edges.end(), chunk.begin(), chunk.end());
        }
    } else {
        buildLateralRange(0U, edgeCount, network.edges);
    }

    populateCompressedSparseAdjacency(network, workQueue);
    return network;
}

} // namespace derivean::simulation::thermalEvolution
