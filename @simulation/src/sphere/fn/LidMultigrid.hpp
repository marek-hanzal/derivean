#pragma once

#include "sphere/fn/LidBlock.hpp"
#include "sphere/type/IcoGrid.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::sim {

struct MgMidpoint {
    int32_t u{}, v{};
    Block2x2 ru{}, rv{};
};

struct MgVertexGather {
    uint8_t deg{};
    std::array<int32_t, 6> midFine{};
    std::array<int32_t, 6> edgeUM{};
    std::array<int32_t, 6> edgeMM{};
    std::array<uint8_t, 6> mmFlip{};
    std::array<Block2x2, 6> rmu{};
};

struct MgEdgeWing {
    int32_t edgeUW_VW{}, edgeUW_M{}, edgeM_VW{};
    uint8_t flipUW_VW{}, flipUW_M{}, flipM_VW{};
    Block2x2 rUW_u{}, rVW_v{};
};

struct MgEdgeGather {
    int32_t midFine{};
    int32_t edgeUM{}, edgeVM{};
    Block2x2 rmu{}, rmv{};
    std::array<MgEdgeWing, 2> wing{};
};

struct MgTransition {
    std::vector<MgMidpoint> midpoints;
    std::vector<MgVertexGather> vertexGather;
    std::vector<MgEdgeGather> edgeGather;
};

struct LidMultigridHierarchy {
    const IcoGrid* fineGrid{};
    std::vector<IcoGrid> coarseGrids; // levels 0 .. L-1
    std::vector<MgTransition> transitions; // transition l maps coarse level l <-> fine level l+1

    const IcoGrid& gridAt(int level) const {
        return level == int(coarseGrids.size()) ? *fineGrid : coarseGrids[size_t(level)];
    }
    int topLevel() const { return int(coarseGrids.size()); }
};

struct MgLevelData {
    std::vector<Block2x2> diag, inv, edges;
    std::vector<LidRow> rows;
    std::vector<TangentVector> u, b, tmp, res;
};

struct LidMultigridWorkspace {
    std::vector<MgLevelData> levels; // 0 .. L (level L only uses u, b, tmp, res)
    std::array<double, 24 * 24> l0Factor{};
    bool l0Factored{false};

    void ensure(const LidMultigridHierarchy& mg);
};

LidMultigridHierarchy buildLidMultigridHierarchy(const IcoGrid& fineGrid, std::span<const TangentFrame> frames);

void setupLidMultigrid(const LidMultigridHierarchy& mg,
                       std::span<const Block2x2> fineDiag,
                       std::span<const Block2x2> fineInv,
                       std::span<const Block2x2> fineEdges,
                       LidMultigridWorkspace& ws, Workers* workers);

void applyLidMultigridVcycle(const LidMultigridHierarchy& mg,
                             std::span<const LidRow> fineRows,
                             std::span<const Block2x2> fineInv,
                             LidMultigridWorkspace& ws,
                             std::span<const TangentVector> rhs,
                             std::span<TangentVector> out,
                             Workers* workers);

} // namespace derivean::sim
