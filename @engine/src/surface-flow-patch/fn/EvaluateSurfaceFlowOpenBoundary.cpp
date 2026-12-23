#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/EvaluateSurfaceFlowOpenBoundaryWaves.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeOutwardDischargeFromSpan(const LocalSurfaceFlowPatch& patch,
                                                     std::span<const double> discharges, std::uint32_t row,
                                                     std::uint32_t column, std::uint8_t openSidesMask) noexcept {
    if (!patch.sharedGraph || patch.gridSideCells < 2U || openSidesMask == 0U) {
        return 0.0;
    }
    const std::uint32_t side = patch.gridSideCells;
    const auto& edges = patch.sharedGraph->edges;
    double weightedOutwardVolumeRate = 0.0;
    double totalOpenFaceLength = 0.0;

    if (column == 0U && (openSidesMask & 0x01U) != 0U) {
        const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, 0U, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * (-discharges[edgeIndex]);
        totalOpenFaceLength += length;
    }
    if (column + 1U == side && (openSidesMask & 0x02U) != 0U) {
        const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, side - 2U, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * discharges[edgeIndex];
        totalOpenFaceLength += length;
    }
    if (row == 0U && (openSidesMask & 0x04U) != 0U) {
        const std::size_t edgeIndex = verticalInternalEdgeIndex(0U, column, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * (-discharges[edgeIndex]);
        totalOpenFaceLength += length;
    }
    if (row + 1U == side && (openSidesMask & 0x08U) != 0U) {
        const std::size_t edgeIndex = verticalInternalEdgeIndex(side - 2U, column, side);
        const double length = edges[edgeIndex].edgeLengthMeters;
        weightedOutwardVolumeRate += length * discharges[edgeIndex];
        totalOpenFaceLength += length;
    }
    return totalOpenFaceLength > 0.0 ? (weightedOutwardVolumeRate / totalOpenFaceLength) : 0.0;
}

[[nodiscard]] double computeExternalDischargeForCell(const LocalSurfaceFlowPatch& patch,
                                                     const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                                     const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                                     std::uint32_t column, std::uint8_t openSidesMask) noexcept {
    if (!patch.sharedGraph || patch.gridSideCells < 2U || openSidesMask == 0U ||
        patch.cellDirectionsUnit.size() != patch.state.cells.size()) {
        return 0.0;
    }
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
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
    return cell.mobileDepthMeters *
           computeCellOpenBoundaryOutwardProjection(patch, row, column, openSidesMask, velocity);
}

} // namespace

double computeCellOpenBoundaryOutwardProjection(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                                std::uint32_t column, std::uint8_t openSidesMask,
                                                glm::dvec3 tangentVector) noexcept {
    if (!patch.sharedGraph || patch.gridSideCells < 2U || openSidesMask == 0U ||
        patch.cellDirectionsUnit.size() != patch.state.cells.size()) {
        return 0.0;
    }
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
    const auto& edges = patch.sharedGraph->edges;
    const glm::dvec3 cellDirection = patch.cellDirectionsUnit[cellIndex];
    double weightedOutwardProjection = 0.0;
    double totalOpenFaceLength = 0.0;
    const auto accumulateFace = [&](std::size_t neighborIndex, std::size_t edgeIndex) noexcept {
        const glm::dvec3 outwardChord = cellDirection - patch.cellDirectionsUnit[neighborIndex];
        const double chordLength = glm::length(outwardChord);
        const double faceLength = edges[edgeIndex].edgeLengthMeters;
        if (chordLength > 1.0e-15 && faceLength > 0.0) {
            weightedOutwardProjection += faceLength * glm::dot(tangentVector, outwardChord / chordLength);
            totalOpenFaceLength += faceLength;
        }
    };
    if (column == 0U && (openSidesMask & 0x01U) != 0U) {
        accumulateFace(cellIndex + 1U, horizontalInternalEdgeIndex(row, 0U, side));
    }
    if (column + 1U == side && (openSidesMask & 0x02U) != 0U) {
        accumulateFace(cellIndex - 1U, horizontalInternalEdgeIndex(row, side - 2U, side));
    }
    if (row == 0U && (openSidesMask & 0x04U) != 0U) {
        accumulateFace(cellIndex + side, verticalInternalEdgeIndex(0U, column, side));
    }
    if (row + 1U == side && (openSidesMask & 0x08U) != 0U) {
        accumulateFace(cellIndex - side, verticalInternalEdgeIndex(side - 2U, column, side));
    }
    return totalOpenFaceLength > 0.0 ? (weightedOutwardProjection / totalOpenFaceLength) : 0.0;
}

double computeCellOpenBoundaryOutwardDischarge(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                               std::uint32_t column, std::uint8_t openSidesMask) noexcept {
    return computeOutwardDischargeFromSpan(patch, patch.state.edgeUnitDischargesSquareMetersPerSecond, row, column,
                                           openSidesMask);
}

double computeCellOpenBoundaryExternalDischarge(const LocalSurfaceFlowPatch& patch,
                                                const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                                std::uint32_t column, std::uint8_t openSidesMask) noexcept {
    const std::size_t cellIndex = static_cast<std::size_t>(row) * patch.gridSideCells + column;
    if (cellIndex >= patch.state.cells.size()) {
        return 0.0;
    }
    return computeExternalDischargeForCell(patch, patch.state.cells[cellIndex], forcing, row, column, openSidesMask);
}

double computeTileRimOpenFaceLengthMeters(const simulation::surfaceFlow::SurfaceFlowGraph& graph, std::uint32_t row,
                                          std::uint32_t column, std::uint32_t side,
                                          std::uint8_t openSidesMask) noexcept {
    double openFaceLength = 0.0;
    if (column == 0U && (openSidesMask & 0x01U) != 0U) {
        openFaceLength += graph.edges[horizontalInternalEdgeIndex(row, 0U, side)].edgeLengthMeters;
    }
    if (column + 1U == side && (openSidesMask & 0x02U) != 0U) {
        openFaceLength += graph.edges[horizontalInternalEdgeIndex(row, side - 2U, side)].edgeLengthMeters;
    }
    if (row == 0U && (openSidesMask & 0x04U) != 0U) {
        openFaceLength += graph.edges[verticalInternalEdgeIndex(0U, column, side)].edgeLengthMeters;
    }
    if (row + 1U == side && (openSidesMask & 0x08U) != 0U) {
        openFaceLength += graph.edges[verticalInternalEdgeIndex(side - 2U, column, side)].edgeLengthMeters;
    }
    return openFaceLength;
}

void applyCellOpenBoundaryCharacteristicWithDischarges(const LocalSurfaceFlowPatch& patch,
                                                       std::span<const double> internalDischarges,
                                                       const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                                       std::uint32_t column, double openFaceLengthMeters,
                                                       double cellAreaSquareMeters,
                                                       simulation::surfaceFlow::SurfaceFlowCellState& cellInOut,
                                                       std::uint8_t openSidesMask, double elapsedSeconds) noexcept {
    const std::size_t cellIndex = static_cast<std::size_t>(row) * patch.gridSideCells + column;
    if (openSidesMask != 0U && openFaceLengthMeters > 0.0 && cellAreaSquareMeters > 0.0 &&
        cellInOut.gravityMetersPerSecondSquared > 0.0 &&
        cellInOut.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
        // Linearized shallow-water Riemann-characteristic open boundary (Flather 1976; Blayo & Debreu 2005):
        // Q_out = L * [0.5 * (q_interior + q_external) + 0.5 * c * (eta - eta_external)].
        const double waveCelerity = std::sqrt(cellInOut.gravityMetersPerSecondSquared * cellInOut.mobileDepthMeters);
        const double maximumDischarge =
            defaultLocalFlowFlatherMaximumFroudeNumber * waveCelerity * cellInOut.mobileDepthMeters;
        double externalWaveElevationMeters = 0.0;
        double externalWaveOutwardDischarge = 0.0;
        evaluateOpenBoundaryOceanWaveCharacteristic(patch, cellInOut, cellIndex, row, column, openSidesMask,
                                                    elapsedSeconds, waveCelerity, externalWaveElevationMeters,
                                                    externalWaveOutwardDischarge);
        const double interiorOutwardDischarge =
            std::clamp(computeOutwardDischargeFromSpan(patch, internalDischarges, row, column, openSidesMask),
                       -maximumDischarge, maximumDischarge);
        const double externalOutwardDischarge =
            std::clamp(computeExternalDischargeForCell(patch, cellInOut, forcing, row, column, openSidesMask) +
                           externalWaveOutwardDischarge,
                       -maximumDischarge, maximumDischarge);
        cellInOut.boundaryRelaxationRatePerSecond = 0.5 * (openFaceLengthMeters / cellAreaSquareMeters) * waveCelerity;
        cellInOut.boundaryPrescribedHeadMeters =
            patch.cellBaseElevationsMeters[cellIndex] +
            cellInOut.tidalPotentialJoulesPerKilogram / cellInOut.gravityMetersPerSecondSquared +
            externalWaveElevationMeters - (interiorOutwardDischarge + externalOutwardDischarge) / waveCelerity;
    } else {
        cellInOut.boundaryRelaxationRatePerSecond = 0.0;
        cellInOut.boundaryPrescribedHeadMeters = patch.cellBaseElevationsMeters[cellIndex];
    }
}

void applyCellOpenBoundaryCharacteristic(const LocalSurfaceFlowPatch& patch,
                                         const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                         std::uint32_t column, double openFaceLengthMeters, double cellAreaSquareMeters,
                                         simulation::surfaceFlow::SurfaceFlowCellState& cellInOut,
                                         std::uint8_t openSidesMask, double elapsedSeconds) noexcept {
    applyCellOpenBoundaryCharacteristicWithDischarges(patch, patch.state.edgeUnitDischargesSquareMetersPerSecond,
                                                      forcing, row, column, openFaceLengthMeters, cellAreaSquareMeters,
                                                      cellInOut, openSidesMask, elapsedSeconds);
}

} // namespace derivean::engine::surfaceFlowPatch
