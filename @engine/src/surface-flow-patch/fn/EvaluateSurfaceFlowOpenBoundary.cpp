#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {

double computeCellOpenBoundaryOutwardDischarge(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                               std::uint32_t column) noexcept {
    if (!patch.sharedGraph || patch.gridSideCells < 2U) {
        return 0.0;
    }
    const std::uint32_t side = patch.gridSideCells;
    const auto& edges = patch.sharedGraph->edges;
    const auto& discharges = patch.state.edgeUnitDischargesSquareMetersPerSecond;
    double weightedOutwardVolumeRate = 0.0;
    double totalOpenFaceLength = 0.0;

    if (column == 0U) {
        const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, 0U, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * (-discharges[edgeIndex]);
        totalOpenFaceLength += length;
    }
    if (column + 1U == side) {
        const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, side - 2U, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * discharges[edgeIndex];
        totalOpenFaceLength += length;
    }
    if (row == 0U) {
        const std::size_t edgeIndex = verticalInternalEdgeIndex(0U, column, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * (-discharges[edgeIndex]);
        totalOpenFaceLength += length;
    }
    if (row + 1U == side) {
        const std::size_t edgeIndex = verticalInternalEdgeIndex(side - 2U, column, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * discharges[edgeIndex];
        totalOpenFaceLength += length;
    }
    return totalOpenFaceLength > 0.0 ? (weightedOutwardVolumeRate / totalOpenFaceLength) : 0.0;
}

double computeCellOpenBoundaryExternalDischarge(const LocalSurfaceFlowPatch& patch,
                                                const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                                std::uint32_t column) noexcept {
    if (!patch.sharedGraph || patch.gridSideCells < 2U || patch.cellDirectionsUnit.size() != patch.state.cells.size()) {
        return 0.0;
    }
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
    const auto& cell = patch.state.cells[cellIndex];
    if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return 0.0;
    }

    glm::dvec3 velocity{0.0, 0.0, 0.0};
    if (cellIndex < patch.cellInitialGlobalTangentVelocitiesMetersPerSecond.size()) {
        velocity += patch.cellInitialGlobalTangentVelocitiesMetersPerSecond[cellIndex];
    }
    if (patch.enableAstronomicalForcing &&
        (forcing.lunarTidalPotentialScale > 0.0 || forcing.solarTidalPotentialScale > 0.0)) {
        velocity += evaluateForcedLaplaceTidalVelocityMetersPerSecond(
            forcing, patch.planetRadiusMeters, patch.cellDirectionsUnit[cellIndex], cell.mobileDepthMeters,
            evaluateCellShearViscosityPascalSeconds(cell), cell.densityKilogramsPerCubicMeter,
            patch.solverConfiguration.turbulentDragCoefficient);
    }
    if (velocity.x == 0.0 && velocity.y == 0.0 && velocity.z == 0.0) {
        return 0.0;
    }

    const auto& edges = patch.sharedGraph->edges;
    const glm::dvec3 cellDirection = patch.cellDirectionsUnit[cellIndex];
    double weightedOutwardSpeed = 0.0;
    double totalOpenFaceLength = 0.0;
    const auto accumulateFace = [&](std::size_t neighborIndex, std::size_t edgeIndex) noexcept {
        const glm::dvec3 outwardChord = cellDirection - patch.cellDirectionsUnit[neighborIndex];
        const double chordLength = glm::length(outwardChord);
        const double faceLength = edges[edgeIndex].edgeLengthMeters;
        if (chordLength > 1.0e-15 && faceLength > 0.0) {
            weightedOutwardSpeed += faceLength * glm::dot(velocity, outwardChord / chordLength);
            totalOpenFaceLength += faceLength;
        }
    };
    if (column == 0U) {
        accumulateFace(cellIndex + 1U, horizontalInternalEdgeIndex(row, 0U, side));
    }
    if (column + 1U == side) {
        accumulateFace(cellIndex - 1U, horizontalInternalEdgeIndex(row, side - 2U, side));
    }
    if (row == 0U) {
        accumulateFace(cellIndex + side, verticalInternalEdgeIndex(0U, column, side));
    }
    if (row + 1U == side) {
        accumulateFace(cellIndex - side, verticalInternalEdgeIndex(side - 2U, column, side));
    }
    return totalOpenFaceLength > 0.0 ? (cell.mobileDepthMeters * (weightedOutwardSpeed / totalOpenFaceLength)) : 0.0;
}

double computeTileRimOpenFaceLengthMeters(const simulation::surfaceFlow::SurfaceFlowGraph& graph, std::uint32_t row,
                                          std::uint32_t column, std::uint32_t side) noexcept {
    double openFaceLength = 0.0;
    if (column == 0U) {
        openFaceLength += graph.edges[horizontalInternalEdgeIndex(row, 0U, side)].edgeLengthMeters;
    }
    if (column + 1U == side) {
        openFaceLength += graph.edges[horizontalInternalEdgeIndex(row, side - 2U, side)].edgeLengthMeters;
    }
    if (row == 0U) {
        openFaceLength += graph.edges[verticalInternalEdgeIndex(0U, column, side)].edgeLengthMeters;
    }
    if (row + 1U == side) {
        openFaceLength += graph.edges[verticalInternalEdgeIndex(side - 2U, column, side)].edgeLengthMeters;
    }
    return openFaceLength;
}

void applyCellOpenBoundaryCharacteristic(const LocalSurfaceFlowPatch& patch,
                                         const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                         std::uint32_t column, double openFaceLengthMeters, double cellAreaSquareMeters,
                                         simulation::surfaceFlow::SurfaceFlowCellState& cellInOut) noexcept {
    const std::size_t cellIndex = static_cast<std::size_t>(row) * patch.gridSideCells + column;
    if (openFaceLengthMeters > 0.0 && cellAreaSquareMeters > 0.0 && cellInOut.gravityMetersPerSecondSquared > 0.0 &&
        cellInOut.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
        // Linearized shallow-water Riemann-characteristic open boundary (Flather 1976; Blayo & Debreu 2005):
        // Q_out = L * [0.5 * (q_interior + q_external) + 0.5 * c * (eta - eta_external)].
        const double waveCelerity = std::sqrt(cellInOut.gravityMetersPerSecondSquared * cellInOut.mobileDepthMeters);
        const double maximumDischarge =
            defaultLocalFlowFlatherMaximumFroudeNumber * waveCelerity * cellInOut.mobileDepthMeters;
        const double interiorOutwardDischarge = std::clamp(computeCellOpenBoundaryOutwardDischarge(patch, row, column),
                                                           -maximumDischarge, maximumDischarge);
        const double externalOutwardDischarge = std::clamp(
            computeCellOpenBoundaryExternalDischarge(patch, forcing, row, column), -maximumDischarge, maximumDischarge);
        cellInOut.boundaryRelaxationRatePerSecond = 0.5 * (openFaceLengthMeters / cellAreaSquareMeters) * waveCelerity;
        cellInOut.boundaryPrescribedHeadMeters =
            patch.cellBaseElevationsMeters[cellIndex] +
            cellInOut.tidalPotentialJoulesPerKilogram / cellInOut.gravityMetersPerSecondSquared -
            (interiorOutwardDischarge + externalOutwardDischarge) / waveCelerity;
    } else {
        cellInOut.boundaryRelaxationRatePerSecond = 0.0;
        cellInOut.boundaryPrescribedHeadMeters = patch.cellBaseElevationsMeters[cellIndex];
    }
}

} // namespace derivean::engine::surfaceFlowPatch
