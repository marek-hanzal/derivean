#include "planetary-isostasy/fn/EvaluateTrenchFlexuralDistribution.hpp"

#include "crust-evolution/schema/CrustBoundaryRole.hpp"
#include "planetary-isostasy/fn/SolvePlateFlexuralComponent.hpp"
#include "planetary-isostasy/schema/FlexuralConductingEdge.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

namespace {

[[nodiscard]] bool accumulateRawSubductionForces(const sphere::VoronoiSphereGrid& grid,
                                                 const crustEvolution::CrustPlanetState& crustState,
                                                 std::vector<double>& rawForcesNewtons,
                                                 double& maximumRawForceNewtonsOutput) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    maximumRawForceNewtonsOutput = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& crustEdge = crustState.edges[edgeIndex];
        if (crustEdge.boundaryRole != crustEvolution::CrustBoundaryRole::OceanicSubduction ||
            crustEdge.subductingSide == 0) {
            continue;
        }
        const auto& meshEdge = grid.edges[edgeIndex];
        if (!std::isfinite(crustEdge.slabPullForcePerMeterNewtons) || !std::isfinite(meshEdge.edgeLengthMeters) ||
            meshEdge.edgeLengthMeters < 0.0) {
            return false;
        }
        if (crustEdge.slabPullForcePerMeterNewtons <= 0.0 || meshEdge.edgeLengthMeters <= 0.0) {
            continue;
        }
        const std::uint32_t subductingCellIndex =
            crustEdge.subductingSide < 0 ? meshEdge.firstCellIndex : meshEdge.secondCellIndex;
        if (subductingCellIndex >= cellCount) {
            return false;
        }
        const double edgeForceNewtons = crustEdge.slabPullForcePerMeterNewtons * meshEdge.edgeLengthMeters;
        if (!std::isfinite(edgeForceNewtons)) {
            return false;
        }
        rawForcesNewtons[subductingCellIndex] += edgeForceNewtons;
        if (!std::isfinite(rawForcesNewtons[subductingCellIndex])) {
            return false;
        }
        maximumRawForceNewtonsOutput = std::max(maximumRawForceNewtonsOutput, rawForcesNewtons[subductingCellIndex]);
    }
    return true;
}

[[nodiscard]] bool collectValidatedConductingEdges(const sphere::VoronoiSphereGrid& grid,
                                                   std::span<const tectonicPlates::TectonicPlateCellState> plateCells,
                                                   const crustEvolution::CrustPlanetState& crustState,
                                                   std::span<const double> flexuralParameterSquared,
                                                   std::vector<FlexuralConductingEdge>& activeEdgesOutput) {
    const std::size_t cellCount = grid.totalCellCount;
    activeEdgesOutput.clear();
    activeEdgesOutput.reserve(grid.edges.size());
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        if (crustState.edges[edgeIndex].boundaryRole != crustEvolution::CrustBoundaryRole::Interior) {
            continue;
        }
        const auto& meshEdge = grid.edges[edgeIndex];
        if (meshEdge.firstCellIndex >= cellCount || meshEdge.secondCellIndex >= cellCount ||
            !std::isfinite(meshEdge.edgeLengthMeters) || meshEdge.edgeLengthMeters < 0.0 ||
            !std::isfinite(meshEdge.centerDistanceMeters) || meshEdge.centerDistanceMeters <= 0.0) {
            return false;
        }
        if (meshEdge.firstCellIndex == meshEdge.secondCellIndex || meshEdge.edgeLengthMeters == 0.0) {
            continue;
        }
        // Require BOTH CrustBoundaryRole::Interior AND matching non-zero plateIdentifier so unplated cells (0) and
        // inter-plate boundaries never transmit elastic bending across distinct plates.
        const std::uint32_t firstPlateIdentifier = plateCells[meshEdge.firstCellIndex].plateIdentifier;
        const std::uint32_t secondPlateIdentifier = plateCells[meshEdge.secondCellIndex].plateIdentifier;
        if (firstPlateIdentifier == 0U || firstPlateIdentifier != secondPlateIdentifier) {
            continue;
        }
        const double firstFlexuralSquared = flexuralParameterSquared[meshEdge.firstCellIndex];
        const double secondFlexuralSquared = flexuralParameterSquared[meshEdge.secondCellIndex];
        if (firstFlexuralSquared <= 0.0 || secondFlexuralSquared <= 0.0) {
            continue;
        }
        // Range-safe harmonic mean a_min / (0.5 + 0.5 * (a_min / a_max)) avoids intermediate a*b overflow up to
        // DBL_MAX.
        const double largerFlexuralSquared = std::max(firstFlexuralSquared, secondFlexuralSquared);
        const double smallerFlexuralSquared = std::min(firstFlexuralSquared, secondFlexuralSquared);
        const double harmonicFlexuralSquared =
            smallerFlexuralSquared / (0.5 + 0.5 * (smallerFlexuralSquared / largerFlexuralSquared));
        const double aspectRatio = meshEdge.edgeLengthMeters / meshEdge.centerDistanceMeters;
        const double conductanceSquareMeters = harmonicFlexuralSquared * aspectRatio;
        if (!std::isfinite(conductanceSquareMeters) || conductanceSquareMeters <= 0.0) {
            return false;
        }
        activeEdgesOutput.push_back({meshEdge.firstCellIndex, meshEdge.secondCellIndex, conductanceSquareMeters});
    }
    return true;
}

} // namespace

bool distributeSubductionTrenchFlexuralForces(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    std::span<const tectonicPlates::TectonicPlateCellState> plateCells,
    const crustEvolution::CrustPlanetState& crustState,
    std::span<const crustEvolution::CrustColumnStratigraphy> cellStratigraphies,
    double surfaceGravityMetersPerSecondSquared, std::vector<double>& distributedSlabPullForcesNewtons) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || grid.cellAreasSquareMeters.size() != cellCount || thermalCells.size() != cellCount ||
        plateCells.size() != cellCount || cellStratigraphies.size() != cellCount ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }
    for (const double cellAreaSquareMeters : grid.cellAreasSquareMeters) {
        if (!std::isfinite(cellAreaSquareMeters) || cellAreaSquareMeters <= 0.0) {
            return false;
        }
    }

    std::vector<double> candidateDistributedForces(cellCount, 0.0);
    if (crustState.edges.size() != grid.edges.size()) {
        if (!crustState.edges.empty()) {
            return false;
        }
        distributedSlabPullForcesNewtons = std::move(candidateDistributedForces);
        return true;
    }

    double maximumRawForceNewtons = 0.0;
    if (!accumulateRawSubductionForces(grid, crustState, candidateDistributedForces, maximumRawForceNewtons)) {
        return false;
    }
    if (maximumRawForceNewtons <= 0.0) {
        distributedSlabPullForcesNewtons = std::move(candidateDistributedForces);
        return true;
    }

    std::vector<double> flexuralParameterSquared(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double effectiveElasticThicknessMeters = computeEffectiveElasticLithosphereThicknessMeters(
            thermalCells[cellIndex].surfaceTemperatureKelvin, thermalCells[cellIndex].mantlePotentialTemperatureKelvin,
            cellStratigraphies[cellIndex].totalLithosphereThicknessMeters);
        const double squaredMetersSquared = computeFlexuralParameterSquaredMetersSquared(
            effectiveElasticThicknessMeters, surfaceGravityMetersPerSecondSquared, grid.planetRadiusMeters);
        if (!std::isfinite(squaredMetersSquared)) {
            return false;
        }
        flexuralParameterSquared[cellIndex] = squaredMetersSquared;
    }

    std::vector<FlexuralConductingEdge> activeEdges;
    if (!collectValidatedConductingEdges(grid, plateCells, crustState, flexuralParameterSquared, activeEdges)) {
        return false;
    }
    if (activeEdges.empty()) {
        distributedSlabPullForcesNewtons = std::move(candidateDistributedForces);
        return true;
    }

    // Build compact CSR adjacency over the single validated edge list to partition loaded plates independently.
    std::vector<std::uint32_t> adjacencyOffsets(cellCount + 1U, 0U);
    for (const auto& edge : activeEdges) {
        ++adjacencyOffsets[edge.firstCellIndex + 1U];
        ++adjacencyOffsets[edge.secondCellIndex + 1U];
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        adjacencyOffsets[cellIndex + 1U] += adjacencyOffsets[cellIndex];
    }
    std::vector<std::uint32_t> adjacencyEdgeIndices(adjacencyOffsets.back());
    std::vector<std::uint32_t> writeOffsets(adjacencyOffsets.begin(),
                                            adjacencyOffsets.begin() + static_cast<std::ptrdiff_t>(cellCount));
    for (std::size_t activeEdgeIndex = 0U; activeEdgeIndex < activeEdges.size(); ++activeEdgeIndex) {
        const auto& edge = activeEdges[activeEdgeIndex];
        adjacencyEdgeIndices[writeOffsets[edge.firstCellIndex]++] = static_cast<std::uint32_t>(activeEdgeIndex);
        adjacencyEdgeIndices[writeOffsets[edge.secondCellIndex]++] = static_cast<std::uint32_t>(activeEdgeIndex);
    }

    std::vector<std::uint8_t> visitedCell(cellCount, 0U);
    std::vector<std::uint8_t> visitedEdge(activeEdges.size(), 0U);
    std::vector<std::uint32_t> globalToLocalIndex(cellCount, 0U);
    std::vector<std::uint32_t> componentGlobalCells;
    std::vector<FlexuralConductingEdge> componentEdges;
    for (std::size_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (candidateDistributedForces[seedCell] <= 0.0 || visitedCell[seedCell] != 0U) {
            continue;
        }
        if (adjacencyOffsets[seedCell] == adjacencyOffsets[seedCell + 1U]) {
            visitedCell[seedCell] = 1U;
            continue;
        }
        componentGlobalCells.clear();
        componentEdges.clear();
        visitedCell[seedCell] = 1U;
        globalToLocalIndex[seedCell] = 0U;
        componentGlobalCells.push_back(static_cast<std::uint32_t>(seedCell));
        for (std::size_t queuePosition = 0U; queuePosition < componentGlobalCells.size(); ++queuePosition) {
            const std::uint32_t currentCell = componentGlobalCells[queuePosition];
            for (std::uint32_t cursor = adjacencyOffsets[currentCell]; cursor < adjacencyOffsets[currentCell + 1U];
                 ++cursor) {
                const std::uint32_t activeEdgeIndex = adjacencyEdgeIndices[cursor];
                const auto& edge = activeEdges[activeEdgeIndex];
                const std::uint32_t neighborCell =
                    edge.firstCellIndex == currentCell ? edge.secondCellIndex : edge.firstCellIndex;
                if (visitedCell[neighborCell] == 0U) {
                    visitedCell[neighborCell] = 1U;
                    globalToLocalIndex[neighborCell] = static_cast<std::uint32_t>(componentGlobalCells.size());
                    componentGlobalCells.push_back(neighborCell);
                }
                if (visitedEdge[activeEdgeIndex] == 0U) {
                    visitedEdge[activeEdgeIndex] = 1U;
                    componentEdges.push_back({globalToLocalIndex[edge.firstCellIndex],
                                              globalToLocalIndex[edge.secondCellIndex], edge.conductanceSquareMeters});
                }
            }
        }
        if (!solveConnectedPlateFlexuralComponent(grid, componentGlobalCells, componentEdges,
                                                  candidateDistributedForces)) {
            return false;
        }
    }

    distributedSlabPullForcesNewtons = std::move(candidateDistributedForces);
    return true;
}

} // namespace derivean::simulation::planetaryIsostasy
