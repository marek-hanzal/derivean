#include "tectonic-plates/fn/RefinePlateSegmentation.hpp"

#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::simulation::tectonicPlates {
namespace {

constexpr std::uint32_t unassignedComponentIndex = std::numeric_limits<std::uint32_t>::max();

} // namespace

void smoothSingleCellPeninsulas(const sphere::VoronoiSphereGrid& grid, std::vector<std::uint32_t>& cellComponents) {
    std::vector<std::uint32_t> nextComponents = cellComponents;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint32_t ownComponent = cellComponents[cellIndex];
        if (ownComponent == unassignedComponentIndex) {
            continue;
        }
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        std::uint8_t sameCount = 0U;
        std::uint32_t dominantOtherComponent = unassignedComponentIndex;
        std::uint8_t dominantOtherCount = 0U;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborComponent = cellComponents[grid.cellNeighborIndices[cellIndex][slot]];
            if (neighborComponent == unassignedComponentIndex) {
                continue;
            }
            if (neighborComponent == ownComponent) {
                ++sameCount;
                continue;
            }
            std::uint8_t countForCandidate = 0U;
            for (std::uint8_t inner = 0U; inner < neighborCount; ++inner) {
                if (cellComponents[grid.cellNeighborIndices[cellIndex][inner]] == neighborComponent) {
                    ++countForCandidate;
                }
            }
            if (countForCandidate > dominantOtherCount ||
                (countForCandidate == dominantOtherCount && neighborComponent < dominantOtherComponent)) {
                dominantOtherCount = countForCandidate;
                dominantOtherComponent = neighborComponent;
            }
        }
        if (sameCount <= 1U && dominantOtherCount >= 4U && dominantOtherComponent != unassignedComponentIndex) {
            nextComponents[cellIndex] = dominantOtherComponent;
        }
    }
    cellComponents = std::move(nextComponents);
}

std::uint32_t mergeSmallPlateComponents(const sphere::VoronoiSphereGrid& grid,
                                        const TectonicPlatePlanetState& plateState,
                                        std::vector<std::uint32_t>& cellComponents, std::uint32_t componentCount) {
    const double minimumAreaSquareMeters = minimumTectonicPlateAreaFraction * grid.totalSurfaceAreaSquareMeters;
    std::vector<double> componentAreas(componentCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (cellComponents[cellIndex] < componentCount) {
            componentAreas[cellComponents[cellIndex]] += grid.cellAreasSquareMeters[cellIndex];
        }
    }

    // Iteratively absorb the smallest sub-threshold fragment into its neighbor sharing the highest intact-edge
    // strength.
    for (std::uint32_t mergePass = 0U; mergePass < componentCount; ++mergePass) {
        std::uint32_t activeCount = 0U;
        std::uint32_t smallestComponent = unassignedComponentIndex;
        double smallestArea = minimumAreaSquareMeters;
        for (std::uint32_t componentIndex = 0U; componentIndex < componentCount; ++componentIndex) {
            if (componentAreas[componentIndex] <= 0.0) {
                continue;
            }
            ++activeCount;
            if (componentAreas[componentIndex] < smallestArea) {
                smallestArea = componentAreas[componentIndex];
                smallestComponent = componentIndex;
            }
        }
        if (activeCount == 0U || smallestComponent == unassignedComponentIndex) {
            break;
        }
        std::unordered_map<std::uint32_t, double> sharedIntegrityByNeighbor;
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t firstComponent = cellComponents[edge.firstCellIndex];
            const std::uint32_t secondComponent = cellComponents[edge.secondCellIndex];
            if (firstComponent == secondComponent || firstComponent == unassignedComponentIndex ||
                secondComponent == unassignedComponentIndex) {
                continue;
            }
            if (firstComponent == smallestComponent || secondComponent == smallestComponent) {
                const std::uint32_t otherComponent =
                    firstComponent == smallestComponent ? secondComponent : firstComponent;
                const auto& edgeState = plateState.edges[edgeIndex];
                const double intactFraction =
                    edgeState.yieldStrengthPascals > 0.0 ? std::max(0.05, 1.0 - edgeState.damage) : 0.05;
                sharedIntegrityByNeighbor[otherComponent] += edge.edgeLengthMeters * intactFraction;
            }
        }
        std::uint32_t targetComponent = unassignedComponentIndex;
        double bestStrength = -1.0;
        for (const auto& [candidate, strength] : sharedIntegrityByNeighbor) {
            if (strength > bestStrength || (strength == bestStrength && candidate < targetComponent)) {
                bestStrength = strength;
                targetComponent = candidate;
            }
        }
        if (targetComponent == unassignedComponentIndex) {
            // Isolated sub-threshold solid floe floating in liquid magma with no adjacent solid plate to join.
            for (std::uint32_t& assigned : cellComponents) {
                if (assigned == smallestComponent) {
                    assigned = unassignedComponentIndex;
                }
            }
            componentAreas[smallestComponent] = 0.0;
            continue;
        }
        for (std::uint32_t& assigned : cellComponents) {
            if (assigned == smallestComponent) {
                assigned = targetComponent;
            }
        }
        componentAreas[targetComponent] += componentAreas[smallestComponent];
        componentAreas[smallestComponent] = 0.0;
    }

    std::vector<std::uint32_t> remap(componentCount, unassignedComponentIndex);
    std::uint32_t compactedCount = 0U;
    for (std::uint32_t& assigned : cellComponents) {
        if (assigned < componentCount) {
            if (remap[assigned] == unassignedComponentIndex) {
                remap[assigned] = compactedCount++;
            }
            assigned = remap[assigned];
        }
    }
    return compactedCount;
}

} // namespace derivean::simulation::tectonicPlates
