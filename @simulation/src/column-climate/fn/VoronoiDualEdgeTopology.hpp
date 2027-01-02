#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "scratch-memory/fn/SoftwarePrefetch.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

inline constexpr std::size_t voronoiLargeEdgeGatherPrefetchLookahead = 6U;

// Streams upcoming large Voronoi edge-table cache lines (18.75 MiB VoronoiSphereEdge + optional 7.50 MiB
// VoronoiDualEdgeGeometry at L6) into L1 with low temporal locality (PRFM PLDL1STRM / PREFETCHNTA) so indirect
// cell-incident-edge gathers overlap DRAM/SLC latency without evicting hot per-cell solver state.
template <typename... EdgeElementTypes>
inline void prefetchCellIncidentLargeEdgesLowLocality(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                      std::size_t lookaheadCellIndex,
                                                      const EdgeElementTypes*... edgeArrays) noexcept {
    scratchMemory::prefetchIndexedElementsLowLocality(grid.cellIncidentEdgeIndices[lookaheadCellIndex].data(),
                                                      grid.cellPolygonVertexCounts[lookaheadCellIndex], edgeArrays...);
}

// Canonical dual-triangle endpoints and tangent geometry for one VoronoiSphereEdge, oriented counter-clockwise around
// edge.firstCellIndex (so edge.cellIncidentEdgeSigns[cell][slot] == +1 traverses start -> end counter-clockwise).
struct VoronoiDualEdgeGeometry {
    std::uint32_t counterClockwiseStartTriangleIndex = 0U;
    std::uint32_t counterClockwiseEndTriangleIndex = 0U;
    core::Vector3Double counterClockwiseUnitTangent{};
    double deltaSineLatitudeStartMinusEnd = 0.0;
    double edgeLengthOverCenterDistance = 0.0;
    double baroclinicEdgeDiffusivityScale = 1.0;
    double baroclinicThermalEdgeDiffusivityScale = 1.0;
};

// Precomputed per-cell static 1-ring least-squares surface gradient weights and Perot (2000) flux-moment transport
// reconstruction weights (eliminating repeated 2x2 normal-equation inversions and edge latitude asin calls in hot
// loops).
struct VoronoiCellLocalOperatorWeights {
    std::uint8_t neighborCount = 0U;
    std::array<std::uint32_t, 6U> neighborCellIndices{};
    std::array<std::uint32_t, 6U> incidentEdgeIndices{};
    std::array<double, 6U> gradientWeightEast{};
    std::array<double, 6U> gradientWeightNorth{};
    std::array<double, 6U> fluxTransportWeightEast{};
    std::array<double, 6U> fluxTransportWeightNorth{};
    double absoluteLatitudeDegrees = 0.0;
    double hadleyAscentTimesPolarTaper = 1.0;
    double hadleySubtropicalSubsidenceWeight = 0.0;
    double snowfallLatitudeMoistureWeight = 1.0;
};

struct VoronoiDualEdgeTopology {
    std::vector<VoronoiDualEdgeGeometry> edges;
    std::vector<VoronoiCellLocalOperatorWeights> cells;
};

// Thread-safe cached lookup mapping every Voronoi edge to its counter-clockwise-ordered dual Delaunay triangles and
// every cell to its precomputed static surface-gradient and Perot flux-transport operator weights.
[[nodiscard]] std::shared_ptr<const VoronoiDualEdgeTopology> acquireVoronoiDualEdgeTopology(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

// Fast precomputed 2x2 least-squares surface tangent gradient grad_s(field) [field_units / m] on a Voronoi cell 1-ring.
inline void computeCellSurfaceTangentGradient(const VoronoiDualEdgeTopology& topology,
                                              std::span<const double> scalarField, std::size_t cellIndex,
                                              double& gradientEastOut, double& gradientNorthOut) noexcept {
    const auto& cellWeights = topology.cells[cellIndex];
    const double selfValue = scalarField[cellIndex];
    double gradientEast = 0.0;
    double gradientNorth = 0.0;
    for (std::uint8_t slot = 0U; slot < cellWeights.neighborCount; ++slot) {
        const double deltaValue = scalarField[cellWeights.neighborCellIndices[slot]] - selfValue;
        gradientEast += cellWeights.gradientWeightEast[slot] * deltaValue;
        gradientNorth += cellWeights.gradientWeightNorth[slot] * deltaValue;
    }
    gradientEastOut = gradientEast;
    gradientNorthOut = gradientNorth;
}

// Grid-only overload for callers without a cached VoronoiDualEdgeTopology.
inline void computeCellSurfaceTangentGradient(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const double> scalarField, std::size_t cellIndex,
                                              double& gradientEastOut, double& gradientNorthOut) noexcept {
    const core::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
    const core::Vector3Double& eastTangent = grid.cellEastTangents[cellIndex];
    const core::Vector3Double& northTangent = grid.cellNorthTangents[cellIndex];
    const double selfValue = scalarField[cellIndex];
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);

    double sumEastEast = 0.0;
    double sumEastNorth = 0.0;
    double sumNorthNorth = 0.0;
    double rightEast = 0.0;
    double rightNorth = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= grid.totalCellCount) {
            continue;
        }
        const core::Vector3Double chord = core::subtractVectors(grid.cellDirections[neighborIndex], centerDirection);
        const double deltaEastMeters = core::computeDotProduct(chord, eastTangent) * planetRadiusMeters;
        const double deltaNorthMeters = core::computeDotProduct(chord, northTangent) * planetRadiusMeters;
        const double deltaValue = scalarField[neighborIndex] - selfValue;
        sumEastEast += deltaEastMeters * deltaEastMeters;
        sumEastNorth += deltaEastMeters * deltaNorthMeters;
        sumNorthNorth += deltaNorthMeters * deltaNorthMeters;
        rightEast += deltaValue * deltaEastMeters;
        rightNorth += deltaValue * deltaNorthMeters;
    }

    const double determinant = sumEastEast * sumNorthNorth - sumEastNorth * sumEastNorth;
    if (determinant > 1.0e-12) {
        gradientEastOut = (sumNorthNorth * rightEast - sumEastNorth * rightNorth) / determinant;
        gradientNorthOut = (sumEastEast * rightNorth - sumEastNorth * rightEast) / determinant;
    } else {
        gradientEastOut = 0.0;
        gradientNorthOut = 0.0;
    }
}

// Fast precomputed cell-centered tangent transport vector (east, north) [m^2/s] from exact outward Voronoi edge volume
// fluxes Q_e [m^3/s] via Perot (2000, JCP 159) area-weighted flux-moment least squares.
inline void reconstructCellTransportFromEdgeFluxes(const VoronoiDualEdgeTopology& topology,
                                                   std::span<const double> edgeVolumeFluxCubicMetersPerSecond,
                                                   std::size_t cellIndex, double& transportEastOut,
                                                   double& transportNorthOut) noexcept {
    const auto& cellWeights = topology.cells[cellIndex];
    double transportEast = 0.0;
    double transportNorth = 0.0;
    for (std::uint8_t slot = 0U; slot < cellWeights.neighborCount; ++slot) {
        const double edgeFlux = edgeVolumeFluxCubicMetersPerSecond[cellWeights.incidentEdgeIndices[slot]];
        transportEast += cellWeights.fluxTransportWeightEast[slot] * edgeFlux;
        transportNorth += cellWeights.fluxTransportWeightNorth[slot] * edgeFlux;
    }
    transportEastOut = transportEast;
    transportNorthOut = transportNorth;
}

// Assembles the area-weighted screened Helmholtz M-matrix system on a VoronoiSphereGrid:
//   (A_i + L^2 * sum_{e} (L_e / d_e)) * u_i - L^2 * sum_{e} (L_e / d_e) * u_j = A_i * source_i.
inline void assembleScreenedHelmholtzVoronoiSystem(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   const VoronoiDualEdgeTopology& topology,
                                                   double smoothingLengthMeters, std::span<const double> sourceField,
                                                   SparseVoronoiLinearSystem& systemOut) {
    const std::uint32_t cellCount = grid.totalCellCount;
    systemOut.resize(cellCount);
    const double lengthSquared = std::max(smoothingLengthMeters, 0.0) * std::max(smoothingLengthMeters, 0.0);

    const auto* edgesData = grid.edges.data();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (static_cast<std::size_t>(cellIndex) + voronoiLargeEdgeGatherPrefetchLookahead < cellCount) {
            prefetchCellIncidentLargeEdgesLowLocality(
                grid, static_cast<std::size_t>(cellIndex) + voronoiLargeEdgeGatherPrefetchLookahead, edgesData);
        }
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        systemOut.neighborCounts[cellIndex] = neighborCount;
        auto& row = systemOut.offDiagonalRows[cellIndex];
        double diagonalSum = cellArea;
        for (std::uint8_t slot = 0U; slot < sparseVoronoiMaximumNeighbors; ++slot) {
            if (slot >= neighborCount) {
                row.neighborCellIndices[slot] = 0U;
                row.offDiagonalWeights[slot] = 0.0;
                continue;
            }
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double conductance = lengthSquared * topology.edges[edgeIndex].edgeLengthOverCenterDistance;
            row.neighborCellIndices[slot] = neighborIndex;
            row.offDiagonalWeights[slot] = -conductance;
            diagonalSum += conductance;
        }
        systemOut.diagonalWeights[cellIndex] = diagonalSum;
        systemOut.rightHandSide[cellIndex] = cellArea * sourceField[cellIndex];
    }
}

// Computes exact divergence-free dual-edge volume fluxes Q_e = scale * (psi_tri[start] - psi_tri[end]) from cell
// streamfunction values (optionally sealing triangles that touch inactive cells when activeCellMask is non-empty).
void populateDualEdgeFluxesFromStreamfunction(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              const VoronoiDualEdgeTopology& topology,
                                              std::span<const double> cellStreamfunction,
                                              std::span<const std::uint8_t> activeCellMask, double fluxScaleFactor,
                                              std::vector<double>& edgeFluxOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnClimate
