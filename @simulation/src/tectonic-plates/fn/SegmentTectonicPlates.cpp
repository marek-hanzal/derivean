#include "tectonic-plates/fn/SegmentTectonicPlates.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/AssignStablePlateIdentifiers.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"
#include "tectonic-plates/fn/RefinePlateSegmentation.hpp"
#include "tectonic-plates/fn/SelectCoherentPlateCores.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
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

} // namespace

void segmentTectonicPlates(const sphere::VoronoiSphereGrid& grid,
                           std::span<const secularThermal::SecularThermalCellState> thermalCells,
                           bool enableTectonicPlates, TectonicPlatePlanetState& plateState) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || plateState.cells.size() != cellCount || plateState.edges.size() != grid.edges.size() ||
        thermalCells.size() != cellCount) {
        return;
    }

    std::vector<std::uint8_t> cellIsSolid(cellCount, 0U);
    std::size_t solidCellCount = 0U;
    if (enableTectonicPlates) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (isLocallySolidLithosphereCell(thermalCells[cellIndex])) {
                cellIsSolid[cellIndex] = 1U;
                ++solidCellCount;
            }
        }
    }
    if (!enableTectonicPlates || solidCellCount == 0U) {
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

    // 1. Select physically separated coherent lithospheric plate cores independently per connected solid component
    //    (each connected component applies the 3% ruptured-edge threshold locally so remote islands never merge it).
    const std::vector<std::uint32_t> coreCells =
        selectCoherentPlateCoreCells(grid, thermalCells, plateState, cellIsSolid);
    if (coreCells.size() <= 1U) {
        assignConnectedSolidComponentIdentifiers(grid, cellIsSolid, previousIdentifiers, plateState);
        return;
    }

    // 2. Grow plate cores across locally solid, highest-integrity, most flow-coherent edges.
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
            if (cellIsSolid[neighborCell] == 0U || cellComponents[neighborCell] != unassignedComponentIndex) {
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

    const std::uint32_t expandedComponentCount = appendConnectedSolidComponents(
        grid, cellIsSolid, unassignedComponentIndex, static_cast<std::uint32_t>(coreCells.size()), cellComponents);
    smoothSingleCellPeninsulas(grid, cellComponents);
    const std::uint32_t finalComponentCount =
        mergeSmallPlateComponents(grid, plateState, cellComponents, expandedComponentCount);
    if (finalComponentCount == 0U) {
        for (auto& cellState : plateState.cells) {
            cellState.plateIdentifier = 0U;
        }
        plateState.plates.clear();
        plateState.activePlateCount = 0U;
        return;
    }
    assignStablePlateIdentifiers(grid, previousIdentifiers, cellComponents, finalComponentCount, plateState);
}

} // namespace derivean::simulation::tectonicPlates
