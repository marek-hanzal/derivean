#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/GridTags.hpp"
#include "grid/type/IcoGrid.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::grid {

// Sparse CSR matrix of exact spherical Voronoi polygon overlaps A_ij = |V_src_i ∩ V_dst_j| (m²),
// following Jones (1999) first-order conservative area-overlap remapping on the sphere.
struct RemapOverlapCsr {
    int32_t srcCells{};
    int32_t dstCells{};
    std::vector<int32_t> rowOffsets;     // size dstCells + 1
    std::vector<int32_t> srcCols;        // source cell index per entry
    std::vector<double> overlapAreaM2;   // m², exact spherical intersection area
    std::vector<double> srcAreaM2;       // m², source Voronoi cell area
    std::vector<double> dstAreaM2;       // m², destination Voronoi cell area
};

// Exact spherical homogeneous barycentric prolongation P_u and transposed adjoint restriction
// R_f = P_u^T (Farhat, Lesoinne & Le Tallec 1998): satisfies sum_k w_jk * x_k == x_j in R³,
// conserving virtual work <f_c, u_c> == <f_f, u_f> and 3D torque on S².
struct BarycentricWorkMap {
    int32_t coarseCells{};
    int32_t fineCells{};
    std::vector<std::array<int32_t, 3>> coarseVerts;
    std::vector<std::array<double, 3>> weights;
    std::vector<int32_t> coarseOffsets;
    std::vector<int32_t> fineIndices;
    std::vector<double> fineWeights;
};

// Maps directed fine dual edges separating coarse macro-domains onto coarse dual edges
// with exact orientation sign, preserving discrete divergence and boundary flux integrals.
struct BoundaryEdgeMap {
    int32_t coarseEdges{};
    int32_t fineEdges{};
    std::vector<int32_t> fineOwner; // macro-domain coarse cell owning each fine cell
    std::vector<int32_t> coarseOffsets;
    std::vector<int32_t> fineEdgeIdx;
    std::vector<double> signedShare;
};

// Cached immutable bidirectional transfer plan between two spherical Voronoi grids.
struct RemapPlan {
    std::shared_ptr<const IcoGrid> src;
    std::shared_ptr<const IcoGrid> dst;
    RemapOverlapCsr srcToDst;
    RemapOverlapCsr dstToSrc;
    BarycentricWorkMap coarseToFineWork;
    BoundaryEdgeMap fineToCoarseEdges;
    bool srcIsCoarser{true};
};

// Compile-time direction-tagged remap plan preventing SrcTag/DstTag reversal even when grid levels match.
template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
struct TypedRemapPlan {
    using src_tag = SrcTag;
    using dst_tag = DstTag;

    std::shared_ptr<const RemapPlan> plan;
    bool isReversed{false};

    TypedRemapPlan() noexcept = default;
    explicit TypedRemapPlan(std::shared_ptr<const RemapPlan> p, bool rev = false) noexcept
        : plan(std::move(p)), isReversed(rev) {}

    [[nodiscard]] explicit operator bool() const noexcept { return static_cast<bool>(plan); }
    [[nodiscard]] const RemapPlan& raw() const noexcept { return *plan; }
    [[nodiscard]] const RemapOverlapCsr& forwardCsr() const noexcept {
        return isReversed ? plan->dstToSrc : plan->srcToDst;
    }
    [[nodiscard]] const RemapOverlapCsr& backwardCsr() const noexcept {
        return isReversed ? plan->srcToDst : plan->dstToSrc;
    }
    [[nodiscard]] TypedRemapPlan<DstTag, SrcTag> reversed() const noexcept {
        return TypedRemapPlan<DstTag, SrcTag>{plan, !isReversed};
    }
    bool operator==(const TypedRemapPlan&) const = default;
};

// Pure geometric 2x2 symmetric tangent tensor in the canonical local geographic tangent frame.
struct TangentTensor2D {
    double xx{};
    double yy{};
    double xy{};
};

// Pure geometric rank-1 axial orientation on S² (direction modulo pi + alignment magnitude 0..1).
struct AxialOrientation {
    geometry::Vec3 axis;
    double strength{};
};

// Pure geometric coverage summary of a boolean cell indicator across overlap areas.
struct BoolCoverage {
    double share{}; // 0..1 area-overlap fraction where indicator is nonzero
    bool any{};
    bool all{};
};

} // namespace derivean::grid
