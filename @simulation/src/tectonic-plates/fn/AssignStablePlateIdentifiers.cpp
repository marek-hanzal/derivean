#include "tectonic-plates/fn/AssignStablePlateIdentifiers.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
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

void assignStagnantLidIdentifier(const sphere::VoronoiSphereGrid& grid,
                                 const std::vector<std::uint32_t>& previousIdentifiers,
                                 TectonicPlatePlanetState& plateState) {
    std::unordered_map<std::uint32_t, double> areaByPreviousIdentifier;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint32_t previousIdentifier = previousIdentifiers[cellIndex];
        if (previousIdentifier != 0U) {
            areaByPreviousIdentifier[previousIdentifier] += grid.cellAreasSquareMeters[cellIndex];
        }
    }
    std::uint32_t lidIdentifier = 0U;
    double largestAreaSquareMeters = -1.0;
    for (const auto& [candidateIdentifier, areaSquareMeters] : areaByPreviousIdentifier) {
        if (areaSquareMeters > largestAreaSquareMeters ||
            (areaSquareMeters == largestAreaSquareMeters && candidateIdentifier < lidIdentifier)) {
            largestAreaSquareMeters = areaSquareMeters;
            lidIdentifier = candidateIdentifier;
        }
    }
    if (lidIdentifier == 0U) {
        lidIdentifier = plateState.nextPlateIdentifier++;
    }
    for (auto& cellState : plateState.cells) {
        cellState.plateIdentifier = lidIdentifier;
    }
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
