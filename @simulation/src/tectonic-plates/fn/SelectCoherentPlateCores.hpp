#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/AssignStablePlateIdentifiers.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::tectonicPlates {

[[nodiscard]] inline double computeEdgeBasalDragAlignmentCosine(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    std::uint32_t edgeIndex) noexcept {
    const auto& edge = grid.edges[edgeIndex];
    const auto firstTangentVelocity = math::projectOntoTangentPlane(
        thermalCells[edge.firstCellIndex].mantleHorizontalVelocityMetersPerSecond, edge.midpointDirection);
    const auto secondTangentVelocity = math::projectOntoTangentPlane(
        thermalCells[edge.secondCellIndex].mantleHorizontalVelocityMetersPerSecond, edge.midpointDirection);
    const double firstSpeed = math::computeVectorLength(firstTangentVelocity);
    const double secondSpeed = math::computeVectorLength(secondTangentVelocity);
    if (firstSpeed <= 1.0e-18 || secondSpeed <= 1.0e-18) {
        return 0.0;
    }
    return std::clamp(math::computeDotProduct(firstTangentVelocity, secondTangentVelocity) / (firstSpeed * secondSpeed),
                      -1.0, 1.0);
}

// Select physically separated coherent lithospheric plate cores independently within each connected solid component
// (cellIsSolid != 0): scores intact plate interiors by component-local RMS-saturated basal driving speed, integrity
// (1 - damage), and local flow alignment, isolating every solid island from both molten magma-ocean regions and
// remote disconnected solid components.
[[nodiscard]] inline std::vector<std::uint32_t> selectCoherentPlateCoreCells(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const TectonicPlatePlanetState& plateState, std::span<const std::uint8_t> cellIsSolid) {
    const std::size_t cellCount = grid.totalCellCount;
    constexpr std::uint32_t unassignedComponentIndex = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> solidComponentIndices(cellCount, unassignedComponentIndex);
    const std::uint32_t solidComponentCount =
        appendConnectedSolidComponents(grid, cellIsSolid, unassignedComponentIndex, 0U, solidComponentIndices);
    if (solidComponentCount == 0U) {
        return {};
    }

    std::vector<std::vector<std::uint32_t>> componentCells(solidComponentCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint32_t componentIndex = solidComponentIndices[cellIndex];
        if (componentIndex < solidComponentCount) {
            componentCells[componentIndex].push_back(static_cast<std::uint32_t>(cellIndex));
        }
    }

    std::vector<double> componentSolidEdgeLengthMeters(solidComponentCount, 0.0);
    std::vector<double> componentRupturedEdgeLengthMeters(solidComponentCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstComponent = solidComponentIndices[edge.firstCellIndex];
        if (firstComponent >= solidComponentCount || firstComponent != solidComponentIndices[edge.secondCellIndex]) {
            continue;
        }
        componentSolidEdgeLengthMeters[firstComponent] += edge.edgeLengthMeters;
        if (plateState.edges[edgeIndex].damage >= lithosphereRuptureDamageThreshold) {
            componentRupturedEdgeLengthMeters[firstComponent] += edge.edgeLengthMeters;
        }
    }

    const double minimumSeparationRadians =
        grid.planetRadiusMeters > 0.0 ? minimumPlateCoreSeparationMeters / grid.planetRadiusMeters : 0.0;
    const double maximumDotProduct = std::cos(std::min(minimumSeparationRadians, std::numbers::pi));
    std::vector<double> coreScores(cellCount, 0.0);
    std::vector<std::uint32_t> allAcceptedCores;

    for (std::uint32_t componentIndex = 0U; componentIndex < solidComponentCount; ++componentIndex) {
        const double solidEdgeLength = componentSolidEdgeLengthMeters[componentIndex];
        const double componentRupturedFraction =
            solidEdgeLength > 0.0 ? (componentRupturedEdgeLengthMeters[componentIndex] / solidEdgeLength) : 0.0;
        if (componentRupturedFraction < minimumComponentRupturedEdgeLengthFraction) {
            continue;
        }
        const auto& cellsInComponent = componentCells[componentIndex];
        double speedSquaredAreaSum = 0.0;
        double solidAreaSum = 0.0;
        for (const std::uint32_t cellIndex : cellsInComponent) {
            const double speed = thermalCells[cellIndex].mantleHorizontalSpeedMetersPerSecond;
            const double area = grid.cellAreasSquareMeters[cellIndex];
            speedSquaredAreaSum += speed * speed * area;
            solidAreaSum += area;
        }
        const double rootMeanSquareHorizontalSpeed =
            solidAreaSum > 0.0 ? std::sqrt(speedSquaredAreaSum / solidAreaSum) : 0.0;
        if (rootMeanSquareHorizontalSpeed <= 1.0e-18) {
            continue;
        }

        double maximumCoreScore = 0.0;
        for (const std::uint32_t cellIndex : cellsInComponent) {
            const double speed = thermalCells[cellIndex].mantleHorizontalSpeedMetersPerSecond;
            const double speedWeight = speed / (speed + 0.5 * rootMeanSquareHorizontalSpeed);
            const double integrity = std::clamp(1.0 - plateState.cells[cellIndex].lithosphereDamage, 0.05, 1.0);
            const std::uint8_t sideCount = grid.cellPolygonVertexCounts[cellIndex];
            double alignmentSum = 0.0;
            std::uint8_t solidNeighborCount = 0U;
            for (std::uint8_t slot = 0U; slot < sideCount; ++slot) {
                if (solidComponentIndices[grid.cellNeighborIndices[cellIndex][slot]] != componentIndex) {
                    continue;
                }
                alignmentSum += std::max(0.0, computeEdgeBasalDragAlignmentCosine(
                                                  grid, thermalCells, grid.cellIncidentEdgeIndices[cellIndex][slot]));
                ++solidNeighborCount;
            }
            const double meanAlignment =
                solidNeighborCount > 0U ? alignmentSum / static_cast<double>(solidNeighborCount) : 0.0;
            const double score = speedWeight * integrity * meanAlignment;
            coreScores[cellIndex] = score;
            maximumCoreScore = std::max(maximumCoreScore, score);
        }
        if (maximumCoreScore <= 1.0e-9) {
            continue;
        }

        std::vector<std::uint32_t> candidateCores;
        const double minimumCoreScore = 0.15 * maximumCoreScore;
        for (const std::uint32_t cellIndex : cellsInComponent) {
            const double score = coreScores[cellIndex];
            if (score <= minimumCoreScore) {
                continue;
            }
            bool isLocalMaximum = true;
            const std::uint8_t sideCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < sideCount; ++slot) {
                const std::uint32_t neighborCell = grid.cellNeighborIndices[cellIndex][slot];
                if (solidComponentIndices[neighborCell] != componentIndex) {
                    continue;
                }
                if (coreScores[neighborCell] > score ||
                    (coreScores[neighborCell] == score && neighborCell < cellIndex)) {
                    isLocalMaximum = false;
                    break;
                }
            }
            if (isLocalMaximum) {
                candidateCores.push_back(cellIndex);
            }
        }

        std::sort(candidateCores.begin(), candidateCores.end(), [&](std::uint32_t first, std::uint32_t second) {
            if (coreScores[first] != coreScores[second]) {
                return coreScores[first] > coreScores[second];
            }
            return first < second;
        });

        std::vector<std::uint32_t> componentAcceptedCores;
        for (const std::uint32_t candidate : candidateCores) {
            const auto& candidateDirection = grid.cellDirections[candidate];
            bool separated = true;
            for (const std::uint32_t accepted : componentAcceptedCores) {
                if (math::computeDotProduct(candidateDirection, grid.cellDirections[accepted]) > maximumDotProduct) {
                    separated = false;
                    break;
                }
            }
            if (separated) {
                componentAcceptedCores.push_back(candidate);
                allAcceptedCores.push_back(candidate);
            }
        }
    }
    return allAcceptedCores;
}

} // namespace derivean::simulation::tectonicPlates
