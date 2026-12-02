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

// Compact float32-only prolongation & restriction tables streamed in every V-cycle
// (2.6-2.8x smaller than double Galerkin setup structs MgMidpoint / MgVertexGather).
struct MgMidpointF32 {
    int32_t u{}, v{};
    ColBlock2x2F32 ruF32{}, rvF32{};
};

struct MgVertexRestrictF32 {
    uint8_t deg{};
    std::array<int32_t, 6> midFine{};
    std::array<ColBlock2x2F32, 6> rmuTF32{};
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
    std::vector<MgMidpointF32> prolongF32;
    std::vector<MgVertexGather> vertexGather;
    std::vector<MgVertexRestrictF32> restrictF32;
    std::vector<MgEdgeGather> edgeGather;
};

struct LidMultigridHierarchy {
    const IcoGrid* fineGrid{};
    std::vector<IcoGrid> coarseGrids; // levels 0 .. L-1
    std::vector<MgTransition> transitions; // transition l maps coarse level l <-> fine level l+1
    std::vector<std::vector<std::array<int32_t, 6>>> levelNbr; // immutable padded neighbor table per level 0 .. L

    const IcoGrid& gridAt(int level) const {
        return level == int(coarseGrids.size()) ? *fineGrid : coarseGrids[size_t(level)];
    }
    int topLevel() const { return int(coarseGrids.size()); }
};

struct MgLevelData {
    // Double-precision coarse Galerkin operators (levels 0..L-1) preserve basal drag M
    // even at K/M > 1e7 (cold planets, Tp <= 1050 K); V-cycle smoothers stream 112 B LidRowF32 + 16 B invDiag.
    std::vector<Block2x2> diag, edges;
    std::vector<LidRowF32> rows;
    std::vector<ColBlock2x2F32> invDiag;
    std::vector<TangentVectorF32> u, b, tmp, res;
};

struct LidMultigridWorkspace {
    std::vector<MgLevelData> levels; // 0 .. L (level L holds float u/b/tmp/res for mixed-precision V-cycle)
    std::vector<double> blockDot;
    std::array<double, 24 * 24> l0Factor{};
    bool l0Factored{false};

    void ensure(const LidMultigridHierarchy& mg);
};

LidMultigridHierarchy buildLidMultigridHierarchy(const IcoGrid& fineGrid, std::span<const TangentFrame> frames);

void setupLidMultigrid(const LidMultigridHierarchy& mg,
                       std::span<const Block2x2> fineDiag,
                       std::span<const Block2x2> fineEdges,
                       LidMultigridWorkspace& ws, Workers* workers);

// First-step Chebyshev smoother weight exported so solvePcg can fuse L6 float32 RHS conversion
// and step-1 pre-smoothing into the residual update sweep without an extra barrier.
inline constexpr float LidChebOmega1 = float(1.0 / (1.70 + 1.35 * 0.70710678118654752440));

// Applies mixed-precision float32 symmetric SPD V-cycle preconditioner out = M_V^-1 rhs
// and returns exact double fused dot(rhs, out). When finePreStep1Ready is true, levels[L].b
// and levels[L].tmp already hold float(rhs) and invDiag * float(rhs) * LidChebOmega1.
double applyLidMultigridVcycle(const LidMultigridHierarchy& mg,
                               std::span<const LidRowF32> fineRows,
                               std::span<const ColBlock2x2F32> fineInvDiag,
                               LidMultigridWorkspace& ws,
                               std::span<const TangentVector> rhs,
                               std::span<TangentVector> out,
                               Workers* workers,
                               bool finePreStep1Ready = false);

} // namespace derivean::sim
