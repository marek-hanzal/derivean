#include "column-tectonics/fn/EvaluateSecularPlateKinematics.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

double computeCommittedPlateMaximumCellFluxRatePerSecond(
    const planetColumns::PlanetColumns& columns,
    const planetColumns::CompactColumnGridGeometry& compactGeometry) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    double maximumFluxRate = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const core::Vector3Double velocitySelf = core::addVectors(
            core::scaleVector(grid.cellEastTangents[cellIndex], columns.plateVelocityEastMetersPerSecond[cellIndex]),
            core::scaleVector(grid.cellNorthTangents[cellIndex], columns.plateVelocityNorthMetersPerSecond[cellIndex]));
        const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        double outflowAreaRate = 0.0;
        double inflowAreaRate = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirst = (edge.firstCellIndex == cellIndex);
            const std::uint32_t neighborCell = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const core::Vector3Double velocityNeighbor =
                core::addVectors(core::scaleVector(grid.cellEastTangents[neighborCell],
                                                   columns.plateVelocityEastMetersPerSecond[neighborCell]),
                                 core::scaleVector(grid.cellNorthTangents[neighborCell],
                                                   columns.plateVelocityNorthMetersPerSecond[neighborCell]));
            const double edgeNormalVelocity =
                0.5 * (core::computeDotProduct(velocitySelf,
                                               isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond) -
                       core::computeDotProduct(velocityNeighbor,
                                               isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst));
            const double fluxAreaRate = edgeNormalVelocity * edgeMetricsPointer[edgeIndex].edgeLengthMeters;
            if (fluxAreaRate > 0.0) {
                outflowAreaRate += fluxAreaRate;
            } else if (fluxAreaRate < 0.0) {
                inflowAreaRate += -fluxAreaRate;
            }
        }
        maximumFluxRate = std::max(maximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
    }
    return maximumFluxRate;
}

bool canUseQuasiStaticSecularPlateFlow(const planetColumns::PlanetColumns& columns, double durationSeconds) noexcept {
    if (!(durationSeconds > 0.0) || durationSeconds > quasiStaticSecularPlateVelocityThresholdSeconds) {
        return false;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    bool hasCommittedPlateVelocity = false;
    std::uint32_t moltenColumnCount = 0U;
    const std::uint32_t moltenThresholdCount = (cellCount + 99U) / 100U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.plateVelocityEastMetersPerSecond[cellIndex] != 0.0 ||
            columns.plateVelocityNorthMetersPerSecond[cellIndex] != 0.0) {
            hasCommittedPlateVelocity = true;
        }
        if (columns.surfaceLiquidFraction[cellIndex] > planetColumns::crustMeltPercolationThreshold) {
            ++moltenColumnCount;
            if (moltenColumnCount >= moltenThresholdCount) {
                return false;
            }
        }
    }
    return hasCommittedPlateVelocity;
}

} // namespace derivean::simulation::columnTectonics::detail
