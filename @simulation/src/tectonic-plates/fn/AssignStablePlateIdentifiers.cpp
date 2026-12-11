#include "tectonic-plates/fn/AssignStablePlateIdentifiers.hpp"

#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <queue>
#include <unordered_map>
#include <vector>

namespace derivean::simulation::tectonicPlates {
namespace {

struct PlateOverlapCandidate {
    std::uint32_t previousPlateIdentifier = 0U;
    std::uint32_t componentIndex = 0U;
    double overlapAreaSquareMeters = 0.0;
};

} // namespace

std::uint32_t appendConnectedSolidComponents(const sphere::VoronoiSphereGrid& grid,
                                             std::span<const std::uint8_t> cellIsSolid,
                                             std::uint32_t unassignedComponentIndex,
                                             std::uint32_t initialComponentCount,
                                             std::vector<std::uint32_t>& cellComponents) {
    const std::size_t cellCount = grid.totalCellCount;
    std::uint32_t componentCount = initialComponentCount;
    std::queue<std::uint32_t> pendingCells;
    for (std::size_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (cellIsSolid[seedCell] == 0U || cellComponents[seedCell] != unassignedComponentIndex) {
            continue;
        }
        const std::uint32_t assignedComponent = componentCount++;
        cellComponents[seedCell] = assignedComponent;
        pendingCells.push(static_cast<std::uint32_t>(seedCell));
        while (!pendingCells.empty()) {
            const std::uint32_t currentCell = pendingCells.front();
            pendingCells.pop();
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[currentCell];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborCell = grid.cellNeighborIndices[currentCell][slot];
                if (cellIsSolid[neighborCell] == 0U || cellComponents[neighborCell] != unassignedComponentIndex) {
                    continue;
                }
                cellComponents[neighborCell] = assignedComponent;
                pendingCells.push(neighborCell);
            }
        }
    }
    return componentCount;
}

void assignConnectedSolidComponentIdentifiers(const sphere::VoronoiSphereGrid& grid,
                                              std::span<const std::uint8_t> cellIsSolid,
                                              const std::vector<std::uint32_t>& previousIdentifiers,
                                              TectonicPlatePlanetState& plateState) {
    constexpr std::uint32_t unassignedComponentIndex = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> cellComponents(grid.totalCellCount, unassignedComponentIndex);
    const std::uint32_t rawComponentCount =
        appendConnectedSolidComponents(grid, cellIsSolid, unassignedComponentIndex, 0U, cellComponents);
    if (rawComponentCount == 0U) {
        for (auto& cellState : plateState.cells) {
            cellState.plateIdentifier = 0U;
        }
        plateState.plates.clear();
        plateState.activePlateCount = 0U;
        return;
    }

    // Drop isolated sub-plate solid floes surrounded by liquid magma until they coalesce to coherent plate area.
    const double minimumAreaSquareMeters = minimumTectonicPlateAreaFraction * grid.totalSurfaceAreaSquareMeters;
    std::vector<double> componentAreas(rawComponentCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (cellComponents[cellIndex] < rawComponentCount) {
            componentAreas[cellComponents[cellIndex]] += grid.cellAreasSquareMeters[cellIndex];
        }
    }
    std::vector<std::uint32_t> remap(rawComponentCount, unassignedComponentIndex);
    std::uint32_t compactedCount = 0U;
    for (std::uint32_t componentIndex = 0U; componentIndex < rawComponentCount; ++componentIndex) {
        if (componentAreas[componentIndex] >= minimumAreaSquareMeters) {
            remap[componentIndex] = compactedCount++;
        }
    }
    for (std::uint32_t& assigned : cellComponents) {
        assigned = assigned < rawComponentCount ? remap[assigned] : unassignedComponentIndex;
    }
    if (compactedCount == 0U) {
        for (auto& cellState : plateState.cells) {
            cellState.plateIdentifier = 0U;
        }
        plateState.plates.clear();
        plateState.activePlateCount = 0U;
        return;
    }
    assignStablePlateIdentifiers(grid, previousIdentifiers, cellComponents, compactedCount, plateState);
}

void assignStablePlateIdentifiers(const sphere::VoronoiSphereGrid& grid,
                                  const std::vector<std::uint32_t>& previousIdentifiers,
                                  const std::vector<std::uint32_t>& cellComponents, std::uint32_t componentCount,
                                  TectonicPlatePlanetState& plateState) {
    std::unordered_map<std::uint64_t, double> overlapByPair;
    overlapByPair.reserve(static_cast<std::size_t>(componentCount) * 4U);
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint32_t previousIdentifier = previousIdentifiers[cellIndex];
        const std::uint32_t componentIndex = cellComponents[cellIndex];
        if (previousIdentifier == 0U || componentIndex >= componentCount) {
            continue;
        }
        const std::uint64_t key =
            (static_cast<std::uint64_t>(previousIdentifier) << 32U) | static_cast<std::uint64_t>(componentIndex);
        overlapByPair[key] += grid.cellAreasSquareMeters[cellIndex];
    }

    std::vector<PlateOverlapCandidate> candidates;
    candidates.reserve(overlapByPair.size());
    for (const auto& [key, overlapArea] : overlapByPair) {
        candidates.push_back(PlateOverlapCandidate{
            static_cast<std::uint32_t>(key >> 32U),
            static_cast<std::uint32_t>(key & 0xFFFFFFFFULL),
            overlapArea,
        });
    }
    std::sort(candidates.begin(), candidates.end(),
              [](const PlateOverlapCandidate& first, const PlateOverlapCandidate& second) {
                  if (first.overlapAreaSquareMeters != second.overlapAreaSquareMeters) {
                      return first.overlapAreaSquareMeters > second.overlapAreaSquareMeters;
                  }
                  if (first.previousPlateIdentifier != second.previousPlateIdentifier) {
                      return first.previousPlateIdentifier < second.previousPlateIdentifier;
                  }
                  return first.componentIndex < second.componentIndex;
              });

    std::vector<std::uint32_t> componentPlateIdentifiers(componentCount, 0U);
    std::unordered_map<std::uint32_t, bool> claimedPreviousIdentifiers;
    for (const auto& candidate : candidates) {
        if (componentPlateIdentifiers[candidate.componentIndex] != 0U ||
            claimedPreviousIdentifiers.contains(candidate.previousPlateIdentifier)) {
            continue;
        }
        componentPlateIdentifiers[candidate.componentIndex] = candidate.previousPlateIdentifier;
        claimedPreviousIdentifiers.emplace(candidate.previousPlateIdentifier, true);
    }
    for (std::uint32_t componentIndex = 0U; componentIndex < componentCount; ++componentIndex) {
        if (componentPlateIdentifiers[componentIndex] == 0U) {
            componentPlateIdentifiers[componentIndex] = plateState.nextPlateIdentifier++;
        }
    }
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint32_t componentIndex = cellComponents[cellIndex];
        plateState.cells[cellIndex].plateIdentifier =
            componentIndex < componentCount ? componentPlateIdentifiers[componentIndex] : 0U;
    }
}

} // namespace derivean::simulation::tectonicPlates
