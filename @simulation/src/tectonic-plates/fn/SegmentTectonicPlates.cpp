#include "tectonic-plates/fn/SegmentTectonicPlates.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/AssignStablePlateIdentifiers.hpp"
#include "tectonic-plates/fn/RefinePlateSegmentation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <queue>
#include <vector>

namespace derivean::simulation::tectonicPlates {
namespace {

constexpr std::uint32_t unassignedComponentIndex = std::numeric_limits<std::uint32_t>::max();

struct WatershedFrontierEntry {
    double edgeCoherenceWeight = 0.0;
    std::uint32_t cellIndex = 0U;
    std::uint32_t componentIndex = 0U;
};

struct WatershedFrontierOrder {
    // Max-heap by edge integrity and basal-drag coherence, with deterministic lowest-index tie-breaking.
    [[nodiscard]] bool operator()(const WatershedFrontierEntry& first,
                                  const WatershedFrontierEntry& second) const noexcept {
        if (first.edgeCoherenceWeight != second.edgeCoherenceWeight) {
            return first.edgeCoherenceWeight < second.edgeCoherenceWeight;
        }
        if (first.cellIndex != second.cellIndex) {
            return first.cellIndex > second.cellIndex;
        }
        return first.componentIndex > second.componentIndex;
    }
};

[[nodiscard]] double computeEdgeBasalDragAlignmentCosine(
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

[[nodiscard]] std::vector<std::uint32_t> selectCoherentPlateCoreCells(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const TectonicPlatePlanetState& plateState) {
    const std::size_t cellCount = grid.totalCellCount;
    double speedSquaredAreaSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double speed = thermalCells[cellIndex].mantleHorizontalSpeedMetersPerSecond;
        speedSquaredAreaSum += speed * speed * grid.cellAreasSquareMeters[cellIndex];
    }
    const double rootMeanSquareHorizontalSpeed =
        grid.totalSurfaceAreaSquareMeters > 0.0 ? std::sqrt(speedSquaredAreaSum / grid.totalSurfaceAreaSquareMeters)
                                                : 0.0;
    if (rootMeanSquareHorizontalSpeed <= 1.0e-18) {
        return {};
    }

    // Score each cell by RMS-saturated coherent basal driving speed weighted by mechanical integrity (1 - damage):
    // peaks lie inside intact plate interiors midway between upwelling ridges (u ~ 0) and downwelling trenches (u ~ 0),
    // and saturating against RMS speed prevents a single localized plume spike from suppressing other plates.
    std::vector<double> coreScores(cellCount, 0.0);
    double maximumCoreScore = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double speed = thermalCells[cellIndex].mantleHorizontalSpeedMetersPerSecond;
        const double speedWeight = speed / (speed + 0.5 * rootMeanSquareHorizontalSpeed);
        const double integrity = std::clamp(1.0 - plateState.cells[cellIndex].lithosphereDamage, 0.05, 1.0);
        const std::uint8_t sideCount = grid.cellPolygonVertexCounts[cellIndex];
        double alignmentSum = 0.0;
        for (std::uint8_t slot = 0U; slot < sideCount; ++slot) {
            alignmentSum += std::max(0.0, computeEdgeBasalDragAlignmentCosine(
                                              grid, thermalCells, grid.cellIncidentEdgeIndices[cellIndex][slot]));
        }
        const double meanAlignment = sideCount > 0U ? alignmentSum / static_cast<double>(sideCount) : 0.0;
        const double score = speedWeight * integrity * meanAlignment;
        coreScores[cellIndex] = score;
        maximumCoreScore = std::max(maximumCoreScore, score);
    }
    if (maximumCoreScore <= 1.0e-9) {
        return {};
    }

    std::vector<std::uint32_t> candidateCores;
    const double minimumCoreScore = 0.15 * maximumCoreScore;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double score = coreScores[cellIndex];
        if (score <= minimumCoreScore) {
            continue;
        }
        bool isLocalMaximum = true;
        const std::uint8_t sideCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < sideCount; ++slot) {
            const std::uint32_t neighborCell = grid.cellNeighborIndices[cellIndex][slot];
            if (coreScores[neighborCell] > score || (coreScores[neighborCell] == score && neighborCell < cellIndex)) {
                isLocalMaximum = false;
                break;
            }
        }
        if (isLocalMaximum) {
            candidateCores.push_back(static_cast<std::uint32_t>(cellIndex));
        }
    }

    std::sort(candidateCores.begin(), candidateCores.end(), [&](std::uint32_t first, std::uint32_t second) {
        if (coreScores[first] != coreScores[second]) {
            return coreScores[first] > coreScores[second];
        }
        return first < second;
    });

    const double minimumSeparationRadians =
        grid.planetRadiusMeters > 0.0 ? minimumPlateCoreSeparationMeters / grid.planetRadiusMeters : 0.0;
    const double maximumDotProduct = std::cos(std::min(minimumSeparationRadians, std::numbers::pi));
    std::vector<std::uint32_t> acceptedCores;
    for (const std::uint32_t candidate : candidateCores) {
        const auto& candidateDirection = grid.cellDirections[candidate];
        bool separated = true;
        for (const std::uint32_t accepted : acceptedCores) {
            if (math::computeDotProduct(candidateDirection, grid.cellDirections[accepted]) > maximumDotProduct) {
                separated = false;
                break;
            }
        }
        if (separated) {
            acceptedCores.push_back(candidate);
        }
    }
    return acceptedCores;
}

} // namespace

void segmentTectonicPlates(const sphere::VoronoiSphereGrid& grid,
                           std::span<const secularThermal::SecularThermalCellState> thermalCells,
                           bool hasSolidLithosphere, TectonicPlatePlanetState& plateState) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || plateState.cells.size() != cellCount || plateState.edges.size() != grid.edges.size() ||
        thermalCells.size() != cellCount) {
        return;
    }

    if (!hasSolidLithosphere) {
        for (auto& cellState : plateState.cells) {
            cellState.plateIdentifier = 0U;
        }
        plateState.plates.clear();
        plateState.activePlateCount = 0U;
        return;
    }

    std::vector<std::uint32_t> previousIdentifiers(cellCount, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        previousIdentifiers[cellIndex] = plateState.cells[cellIndex].plateIdentifier;
    }

    if (plateState.rupturedEdgeFraction < minimumGlobalRupturedEdgeLengthFraction) {
        assignStagnantLidIdentifier(grid, previousIdentifiers, plateState);
        return;
    }

    // 1. Select physically separated coherent lithospheric plate cores in intact interior bands.
    const std::vector<std::uint32_t> coreCells = selectCoherentPlateCoreCells(grid, thermalCells, plateState);
    if (coreCells.size() <= 1U) {
        assignStagnantLidIdentifier(grid, previousIdentifiers, plateState);
        return;
    }

    // 2. Grow plate cores across highest-integrity, most flow-coherent edges so boundaries lock onto fault/ridge/trench
    // seams.
    std::vector<std::uint32_t> cellComponents(cellCount, unassignedComponentIndex);
    std::vector<math::Vector3Double> componentAngularAxes(coreCells.size(), math::Vector3Double{0.0, 0.0, 0.0});
    std::priority_queue<WatershedFrontierEntry, std::vector<WatershedFrontierEntry>, WatershedFrontierOrder> frontier;

    for (std::size_t componentIndex = 0U; componentIndex < coreCells.size(); ++componentIndex) {
        const std::uint32_t seedCell = coreCells[componentIndex];
        cellComponents[seedCell] = static_cast<std::uint32_t>(componentIndex);
        componentAngularAxes[componentIndex] = math::normalizeVector(math::computeCrossProduct(
            grid.cellDirections[seedCell], thermalCells[seedCell].mantleHorizontalVelocityMetersPerSecond));
    }

    const auto enqueueNeighbors = [&](std::uint32_t sourceCell, std::uint32_t componentIndex) {
        const auto& componentAxis = componentAngularAxes[componentIndex];
        const std::uint8_t sideCount = grid.cellPolygonVertexCounts[sourceCell];
        for (std::uint8_t slot = 0U; slot < sideCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[sourceCell][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborCell =
                edge.firstCellIndex == sourceCell ? edge.secondCellIndex : edge.firstCellIndex;
            if (cellComponents[neighborCell] != unassignedComponentIndex) {
                continue;
            }
            const auto& edgeState = plateState.edges[edgeIndex];
            const bool isBroken =
                edgeState.yieldStrengthPascals <= 0.0 || edgeState.damage >= lithosphereRuptureDamageThreshold;
            const double integrity =
                edgeState.yieldStrengthPascals > 0.0 ? std::clamp(1.0 - edgeState.damage, 0.02, 1.0) : 0.02;
            const double edgeAlignment = 0.5 + 0.5 * computeEdgeBasalDragAlignmentCosine(grid, thermalCells, edgeIndex);
            const auto neighborAxis = math::normalizeVector(math::computeCrossProduct(
                grid.cellDirections[neighborCell], thermalCells[neighborCell].mantleHorizontalVelocityMetersPerSecond));
            const double eulerCoherence =
                0.5 + 0.5 * std::clamp(math::computeDotProduct(componentAxis, neighborAxis), -1.0, 1.0);
            frontier.push(WatershedFrontierEntry{
                (isBroken ? 0.15 : 1.0) * integrity * (0.35 * edgeAlignment + 0.65 * eulerCoherence),
                neighborCell,
                componentIndex,
            });
        }
    };

    for (std::size_t componentIndex = 0U; componentIndex < coreCells.size(); ++componentIndex) {
        enqueueNeighbors(coreCells[componentIndex], static_cast<std::uint32_t>(componentIndex));
    }

    while (!frontier.empty()) {
        const auto entry = frontier.top();
        frontier.pop();
        if (cellComponents[entry.cellIndex] != unassignedComponentIndex) {
            continue;
        }
        cellComponents[entry.cellIndex] = entry.componentIndex;
        enqueueNeighbors(entry.cellIndex, entry.componentIndex);
    }

    smoothSingleCellPeninsulas(grid, cellComponents);
    const std::uint32_t finalComponentCount =
        mergeSmallPlateComponents(grid, plateState, cellComponents, static_cast<std::uint32_t>(coreCells.size()));
    if (finalComponentCount <= 1U) {
        assignStagnantLidIdentifier(grid, previousIdentifiers, plateState);
        return;
    }
    assignStablePlateIdentifiers(grid, previousIdentifiers, cellComponents, finalComponentCount, plateState);
}

} // namespace derivean::simulation::tectonicPlates
