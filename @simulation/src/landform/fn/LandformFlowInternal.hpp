#pragma once

#include "core/service/Workers.hpp"
#include "landform/fn/LandformFlow.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::landform::detail {

struct FlowLinks {
    std::array<float, 6> share{};
    float slope{};
};

struct FlowGraph {
    std::vector<double> discharge;
    std::vector<float> elevation;
    std::vector<double> filled;
    std::vector<FlowLinks> links;
    std::vector<int32_t> spillDown;
    std::vector<int8_t> spillSlot;
    std::vector<int32_t> spillOutlet;
    std::vector<int32_t> pfOrder; // downstream-first Priority-Flood order
    std::vector<uint8_t> drains;
    std::vector<uint8_t> visited;
    std::vector<std::pair<double, int32_t>> heap;
    std::vector<int32_t> pitQueue;
    std::vector<std::vector<std::pair<double, int32_t>>> blockSeeds;
    std::vector<int32_t> blockDrains;
    int32_t totalDrains{};
};

template<class Fn>
void forLandformVertices(core::Workers* workers, int count, const Fn& fn) {
    if (workers && count >= 4096) workers->parallelFor(count, fn, 1024);
    else fn(0, count);
}

FlowGraph& sharedFlowGraph();
void runPriorityFlood(FlowGraph& graph, const grid::DetailGrid& grid, std::span<const LandformColumn> column);

} // namespace derivean::landform::detail
