#include "planetary-isostasy/fn/BuildFlexuralGraph.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

namespace {

[[nodiscard]] double sumDirectedConductanceInRow(std::size_t sourceCellIndex, std::size_t targetCellIndex,
                                                 const CompressedFlexuralGraph& graph) noexcept {
    double sumSquareMeters = 0.0;
    if (graph.useSixTapStencil) {
        const std::size_t stencilOffset = sourceCellIndex * 6U;
        for (std::size_t slotIndex = 0U; slotIndex < 6U; ++slotIndex) {
            if (graph.neighborCellIndices[stencilOffset + slotIndex] == targetCellIndex) {
                sumSquareMeters += graph.neighborConductancesSquareMeters[stencilOffset + slotIndex];
            }
        }
        return sumSquareMeters;
    }
    const std::uint32_t rowBegin = graph.rowOffsets[sourceCellIndex];
    const std::uint32_t rowEnd = graph.rowOffsets[sourceCellIndex + 1U];
    for (std::uint32_t entryIndex = rowBegin; entryIndex < rowEnd; ++entryIndex) {
        if (graph.neighborCellIndices[entryIndex] == targetCellIndex) {
            sumSquareMeters += graph.neighborConductancesSquareMeters[entryIndex];
        }
    }
    return sumSquareMeters;
}

[[nodiscard]] bool areGeneralRowConductancesSymmetric(std::size_t cellCount, const CompressedFlexuralGraph& graph) {
    std::vector<std::pair<std::uint64_t, double>> signedUndirectedEntries;
    signedUndirectedEntries.reserve(graph.neighborCellIndices.size());
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint32_t rowBegin = graph.rowOffsets[cellIndex];
        const std::uint32_t rowEnd = graph.rowOffsets[cellIndex + 1U];
        for (std::uint32_t entryIndex = rowBegin; entryIndex < rowEnd; ++entryIndex) {
            const double conductance = graph.neighborConductancesSquareMeters[entryIndex];
            if (conductance <= 0.0) {
                continue;
            }
            const std::uint32_t neighborIndex = graph.neighborCellIndices[entryIndex];
            const std::uint32_t lowerIndex = std::min(static_cast<std::uint32_t>(cellIndex), neighborIndex);
            const std::uint32_t upperIndex = std::max(static_cast<std::uint32_t>(cellIndex), neighborIndex);
            const std::uint64_t pairKey = (static_cast<std::uint64_t>(lowerIndex) << 32U) | upperIndex;
            signedUndirectedEntries.emplace_back(pairKey, cellIndex < neighborIndex ? conductance : -conductance);
        }
    }
    std::stable_sort(signedUndirectedEntries.begin(), signedUndirectedEntries.end(),
                     [](const auto& first, const auto& second) {
                         return first.first < second.first;
                     });
    std::size_t entryIndex = 0U;
    while (entryIndex < signedUndirectedEntries.size()) {
        const std::uint64_t currentKey = signedUndirectedEntries[entryIndex].first;
        double forwardSum = 0.0;
        double reverseSum = 0.0;
        while (entryIndex < signedUndirectedEntries.size() && signedUndirectedEntries[entryIndex].first == currentKey) {
            const double signedValue = signedUndirectedEntries[entryIndex].second;
            if (signedValue > 0.0) {
                forwardSum += signedValue;
            } else {
                reverseSum -= signedValue;
            }
            ++entryIndex;
        }
        if (forwardSum != reverseSum) {
            return false;
        }
    }
    return true;
}

} // namespace

bool buildComponentFlexuralGraph(std::size_t componentCellCount, std::span<const double> componentAreasSquareMeters,
                                 std::span<const FlexuralConductingEdge> componentEdges,
                                 CompressedFlexuralGraph& graphOutput) {
    if (componentCellCount == 0U || componentAreasSquareMeters.size() != componentCellCount) {
        return false;
    }
    std::vector<std::uint32_t> cellDegrees(componentCellCount, 0U);
    std::vector<double> conductanceSums(componentCellCount, 0.0);
    std::uint32_t maximumDegree = 0U;
    for (const auto& edge : componentEdges) {
        if (edge.firstCellIndex >= componentCellCount || edge.secondCellIndex >= componentCellCount ||
            edge.firstCellIndex == edge.secondCellIndex || !std::isfinite(edge.conductanceSquareMeters) ||
            edge.conductanceSquareMeters <= 0.0) {
            return false;
        }
        maximumDegree = std::max(maximumDegree, ++cellDegrees[edge.firstCellIndex]);
        maximumDegree = std::max(maximumDegree, ++cellDegrees[edge.secondCellIndex]);
        conductanceSums[edge.firstCellIndex] += edge.conductanceSquareMeters;
        conductanceSums[edge.secondCellIndex] += edge.conductanceSquareMeters;
    }
    // Sum incident conductances before adding cell area to match validator order identically (e.g. high-degree stars).
    std::vector<double> diagonals(componentCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < componentCellCount; ++cellIndex) {
        const double cellArea = componentAreasSquareMeters[cellIndex];
        const double diagonalEntry = cellArea + conductanceSums[cellIndex];
        if (!std::isfinite(cellArea) || cellArea <= 0.0 || !std::isfinite(diagonalEntry) || diagonalEntry <= 0.0) {
            return false;
        }
        diagonals[cellIndex] = diagonalEntry;
    }

    CompressedFlexuralGraph candidate{};
    candidate.diagonalEntriesSquareMeters = std::move(diagonals);
    if (maximumDegree <= 6U) {
        candidate.useSixTapStencil = true;
        candidate.neighborCellIndices.resize(componentCellCount * 6U);
        candidate.neighborConductancesSquareMeters.assign(componentCellCount * 6U, 0.0);
        for (std::size_t cellIndex = 0U; cellIndex < componentCellCount; ++cellIndex) {
            const std::size_t stencilOffset = cellIndex * 6U;
            for (std::size_t slotIndex = 0U; slotIndex < 6U; ++slotIndex) {
                candidate.neighborCellIndices[stencilOffset + slotIndex] = static_cast<std::uint32_t>(cellIndex);
            }
        }
        std::vector<std::uint8_t> filledSlots(componentCellCount, 0U);
        for (const auto& edge : componentEdges) {
            const std::size_t firstSlot =
                static_cast<std::size_t>(edge.firstCellIndex) * 6U + filledSlots[edge.firstCellIndex]++;
            candidate.neighborCellIndices[firstSlot] = edge.secondCellIndex;
            candidate.neighborConductancesSquareMeters[firstSlot] = edge.conductanceSquareMeters;
            const std::size_t secondSlot =
                static_cast<std::size_t>(edge.secondCellIndex) * 6U + filledSlots[edge.secondCellIndex]++;
            candidate.neighborCellIndices[secondSlot] = edge.firstCellIndex;
            candidate.neighborConductancesSquareMeters[secondSlot] = edge.conductanceSquareMeters;
        }
    } else {
        candidate.useSixTapStencil = false;
        candidate.rowOffsets.assign(componentCellCount + 1U, 0U);
        for (std::size_t cellIndex = 0U; cellIndex < componentCellCount; ++cellIndex) {
            candidate.rowOffsets[cellIndex + 1U] = candidate.rowOffsets[cellIndex] + cellDegrees[cellIndex];
        }
        const std::size_t halfEdgeCount = candidate.rowOffsets.back();
        candidate.neighborCellIndices.resize(halfEdgeCount);
        candidate.neighborConductancesSquareMeters.resize(halfEdgeCount);
        std::vector<std::uint32_t> writeOffsets(candidate.rowOffsets.begin(),
                                                candidate.rowOffsets.begin() +
                                                    static_cast<std::ptrdiff_t>(componentCellCount));
        for (const auto& edge : componentEdges) {
            const std::uint32_t firstOffset = writeOffsets[edge.firstCellIndex]++;
            candidate.neighborCellIndices[firstOffset] = edge.secondCellIndex;
            candidate.neighborConductancesSquareMeters[firstOffset] = edge.conductanceSquareMeters;
            const std::uint32_t secondOffset = writeOffsets[edge.secondCellIndex]++;
            candidate.neighborCellIndices[secondOffset] = edge.firstCellIndex;
            candidate.neighborConductancesSquareMeters[secondOffset] = edge.conductanceSquareMeters;
        }
    }

    graphOutput = std::move(candidate);
    return true;
}

bool isCompressedFlexuralGraphValid(std::size_t cellCount, const double* cellAreasSquareMeters,
                                    const CompressedFlexuralGraph& graph) {
    if (cellCount == 0U || cellAreasSquareMeters == nullptr || graph.diagonalEntriesSquareMeters.size() != cellCount ||
        graph.neighborCellIndices.size() != graph.neighborConductancesSquareMeters.size()) {
        return false;
    }
    std::uint32_t maximumRowDegree = 6U;
    if (graph.useSixTapStencil) {
        if (graph.neighborCellIndices.size() != cellCount * 6U) {
            return false;
        }
    } else {
        if (graph.rowOffsets.size() != cellCount + 1U || graph.rowOffsets.front() != 0U ||
            graph.rowOffsets.back() != graph.neighborCellIndices.size()) {
            return false;
        }
        maximumRowDegree = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (graph.rowOffsets[cellIndex] > graph.rowOffsets[cellIndex + 1U]) {
                return false;
            }
            maximumRowDegree =
                std::max(maximumRowDegree, graph.rowOffsets[cellIndex + 1U] - graph.rowOffsets[cellIndex]);
        }
    }

    constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = cellAreasSquareMeters[cellIndex];
        const double diagonalEntry = graph.diagonalEntriesSquareMeters[cellIndex];
        if (!std::isfinite(cellArea) || cellArea <= 0.0 || !std::isfinite(diagonalEntry) || diagonalEntry <= 0.0) {
            return false;
        }
        const std::size_t rowBegin = graph.useSixTapStencil ? (cellIndex * 6U) : graph.rowOffsets[cellIndex];
        const std::size_t rowEnd = graph.useSixTapStencil ? (rowBegin + 6U) : graph.rowOffsets[cellIndex + 1U];
        double rowConductanceSum = 0.0;
        for (std::size_t entryIndex = rowBegin; entryIndex < rowEnd; ++entryIndex) {
            const std::uint32_t neighborIndex = graph.neighborCellIndices[entryIndex];
            const double conductance = graph.neighborConductancesSquareMeters[entryIndex];
            if (neighborIndex >= cellCount || !std::isfinite(conductance) || conductance < 0.0 ||
                (conductance > 0.0 && neighborIndex == cellIndex)) {
                return false;
            }
            rowConductanceSum += conductance;
        }
        const double expectedDiagonal = cellArea + rowConductanceSum;
        if (!std::isfinite(expectedDiagonal) || std::abs(diagonalEntry - expectedDiagonal) >
                                                    64.0 * machineEpsilon * std::max(diagonalEntry, expectedDiagonal)) {
            return false;
        }
    }

    if (graph.useSixTapStencil || maximumRowDegree <= 16U) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const std::size_t rowBegin = graph.useSixTapStencil ? (cellIndex * 6U) : graph.rowOffsets[cellIndex];
            const std::size_t rowEnd = graph.useSixTapStencil ? (rowBegin + 6U) : graph.rowOffsets[cellIndex + 1U];
            for (std::size_t entryIndex = rowBegin; entryIndex < rowEnd; ++entryIndex) {
                if (graph.neighborConductancesSquareMeters[entryIndex] <= 0.0) {
                    continue;
                }
                const std::uint32_t neighborIndex = graph.neighborCellIndices[entryIndex];
                const double forwardSum = sumDirectedConductanceInRow(cellIndex, neighborIndex, graph);
                const double reverseSum = sumDirectedConductanceInRow(neighborIndex, cellIndex, graph);
                if (forwardSum != reverseSum) {
                    return false;
                }
            }
        }
        return true;
    }
    return areGeneralRowConductancesSymmetric(cellCount, graph);
}

} // namespace derivean::simulation::planetaryIsostasy
