#pragma once

#include "ocean/constant/SeaLevel.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::ocean {

inline constexpr int32_t NoBasinNode = -1;

// Node in the Kruskal binary merge tree (leaves 0..B-1 are local-minimum catchments,
// internal nodes B..2B-2 are saddle merges ordered by non-decreasing mergeHeight).
// Barnes, Callaghan & Wickert (2020, 2021) and Kruskal (1956), docs/credits/landscape.md.
struct MergeNode {
    int32_t parent = NoBasinNode;
    int32_t left = NoBasinNode;
    int32_t right = NoBasinNode;
    int32_t spillTargetLeaf = NoBasinNode; // leaf catchment across parent's MST saddle
    double mergeHeight{};                  // internal node's own saddle height
    double sillHeight{};                   // parent's saddle height (upper fill limit of this node)
    double entryCapacity{};                // combined capacity of left + right at mergeHeight
    double capacity{};                     // total volume capacity of this node up to sillHeight
    double volume{};                       // liquid volume (m^3)
    double saltVolume{};                   // conserved saline water volume (m^3)
};

struct BasinSurface {
    int32_t lowest = NoBasinNode;
    double level = DryWaterLevel;
    double area{};
    double remaining{};
    double saltRemaining{};
    double saltFraction{};
    bool marineDominated{};
    bool settled{};
};

struct CrossEdge {
    int32_t left{};
    int32_t right{};
    double height{};
};

struct BasinWorkspace {
    std::vector<uint32_t> fKeysA, fKeysB;
    std::vector<uint64_t> keysA, keysB;
    std::vector<int32_t> idxA, idxB;
    std::vector<int32_t> downhill;
    std::vector<int32_t> catchment;
    std::vector<MergeNode> nodes;
    std::vector<int32_t> ufParent;
    std::vector<double> compArea, compLevel, compCap;
    std::vector<std::vector<CrossEdge>> crossBlocks;
    std::vector<CrossEdge> crossA, crossB;
    std::vector<uint32_t> edgeFKeysA, edgeFKeysB;
    std::vector<uint64_t> edgeDKeysA, edgeDKeysB;
    std::vector<size_t> visited;
    std::vector<BasinSurface> surface;
};

BasinWorkspace& basinWorkspace();

inline int32_t ufFind(int32_t* __restrict parent, int32_t i) {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

std::span<const int32_t> sortCellsByFloor(std::span<const float> floor, BasinWorkspace& ws, bool& isAllFloat);
std::span<const int32_t> sortCellsByFloor(std::span<const double> floor, BasinWorkspace& ws, bool& isAllFloat);
std::span<const CrossEdge> sortCrossEdges(BasinWorkspace& ws, size_t count, bool isAllFloat);

int32_t buildCatchmentsAndTree(const grid::IcoGrid& grid, std::span<const float> floor,
                               std::span<const int32_t> ordered, bool isAllFloat,
                               std::span<const double> marine, std::span<const double> fresh,
                               BasinWorkspace& ws, core::Workers* workers);
int32_t buildCatchmentsAndTree(const grid::IcoGrid& grid, std::span<const double> floor,
                               std::span<const int32_t> ordered, bool isAllFloat,
                               std::span<const double> marine, std::span<const double> fresh,
                               BasinWorkspace& ws, core::Workers* workers);
void spillBasins(BasinWorkspace& ws, int32_t leafCount);

} // namespace derivean::ocean
