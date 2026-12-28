#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

// Reusable Priority-Flood, steepest-descent D8 receiver graph, CSR topological stack, and discharge accumulation state.
struct MesoscaleRoutingGraph {
    std::uint32_t gridSide = 0U;
    std::vector<double> routedElevationMeters;
    std::vector<std::uint8_t> priorityFloodVisited;
    std::vector<std::uint32_t> priorityFloodOrder;
    std::vector<std::uint32_t> priorityFloodRank;
    std::vector<std::uint32_t> receiverNodeIndices;
    std::vector<double> receiverDistanceMeters;
    std::vector<std::uint32_t> donorCounts;
    std::vector<std::uint32_t> donorOffsets;
    std::vector<std::uint32_t> donorNodeIndices;
    std::vector<std::uint32_t> topologicalStack;
    std::vector<double> accumulatedDischargeCubicMetersPerSecond;
};

} // namespace derivean::engine::mesoscaleIncision
