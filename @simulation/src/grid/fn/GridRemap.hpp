#pragma once

#include "grid/type/GridRemap.hpp"
#include "grid/type/GridTags.hpp"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <unordered_map>
#include <utility>

namespace derivean::core {
class Workers;
} // namespace derivean::core

namespace derivean::grid {

// Returns a thread-safe cached RemapPlan keyed by (src->level, dst->level, src->cells, dst->cells).
std::shared_ptr<const RemapPlan> cachedRemapPlan(std::shared_ptr<const IcoGrid> src,
                                                 std::shared_ptr<const IcoGrid> dst);

// Returns a thread-safe cached direction-tagged TypedRemapPlan<SrcTag, DstTag> with pointer-identity reuse.
template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
std::shared_ptr<const TypedRemapPlan<SrcTag, DstTag>> cachedTypedRemapPlan(std::shared_ptr<const IcoGrid> src,
                                                                           std::shared_ptr<const IcoGrid> dst) {
    auto rawPlan = cachedRemapPlan(std::move(src), std::move(dst));
    static std::mutex cacheMutex;
    static std::unordered_map<const RemapPlan*, std::shared_ptr<const TypedRemapPlan<SrcTag, DstTag>>> cache;
    std::lock_guard<std::mutex> lock(cacheMutex);
    auto& slot = cache[rawPlan.get()];
    if (!slot) slot = std::make_shared<const TypedRemapPlan<SrcTag, DstTag>>(std::move(rawPlan), false);
    return slot;
}

// Pure mathematical transfer primitives on S² (domain-agnostic; physical owners wrap these):
// 1. Extensive integral-conserving transfer (conserves sum(x) to <1e-13 in double).
void remapExtensiveRaw(const RemapOverlapCsr& map, std::span<const double> src,
                       std::span<double> dst, core::Workers* workers = nullptr);

// 2. Area-weighted density average (conserves sum(A * q) to <1e-13 in double).
void remapAreaDensityRaw(const RemapOverlapCsr& map, std::span<const double> src,
                         std::span<double> dst, core::Workers* workers = nullptr);

// 3. Capacity-weighted ratio transfer (conserves sum(C) and sum(C * q) to <1e-13;
//    used by domains for enthalpy-weighted temperature, volume-weighted salinity, etc.).
void remapCapacityWeightedRaw(const RemapOverlapCsr& map, std::span<const double> srcCapacity,
                              std::span<const double> srcIntensive, std::span<double> dstCapacity,
                              std::span<double> dstIntensive, core::Workers* workers = nullptr);

// 4. Virtual-work and 3D-torque-conserving adjoint tangent transfer (Farhat et al. 1998).
void prolongTangentWorkConservingRaw(const RemapPlan& plan, std::span<const geometry::Vec3> coarseVec,
                                     std::span<geometry::Vec3> fineVec, core::Workers* workers = nullptr);
void restrictTangentForceWorkConservingRaw(const RemapPlan& plan, std::span<const geometry::Vec3> fineForce,
                                           std::span<geometry::Vec3> coarseForce, core::Workers* workers = nullptr);

// 5. Parallel-transported 2x2 symmetric tangent tensor remapping.
void remapTangentTensorRaw(const RemapPlan& plan, bool forward,
                           std::span<const TangentTensor2D> srcTensor,
                           std::span<TangentTensor2D> dstTensor, core::Workers* workers = nullptr);

// 6. Parallel-transported rank-1 axial orientation remapping.
void remapAxialOrientationRaw(const RemapPlan& plan, bool forward,
                              std::span<const AxialOrientation> srcAxis,
                              std::span<AxialOrientation> dstAxis, core::Workers* workers = nullptr);

// 7. Area-overlap boolean coverage aggregation (preserves any/all topology alongside fractional area).
void remapBoolCoverageRaw(const RemapOverlapCsr& map, std::span<const uint8_t> srcFlag,
                          std::span<BoolCoverage> dstCoverage, core::Workers* workers = nullptr);

// 8. Oriented dual-edge flux restriction conserving net boundary integrals across macro-domains.
void restrictBoundaryFluxRaw(const BoundaryEdgeMap& map, std::span<const double> fineEdgeFlux,
                             std::span<double> coarseEdgeFlux, core::Workers* workers = nullptr);

// --- Compile-time type-safe tagged wrappers (TypedRemapPlan enforces direction at compile time) ---

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapExtensive(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const double> src,
                    GridSpan<DstTag, double> dst, core::Workers* workers = nullptr) {
    remapExtensiveRaw(plan.forwardCsr(), src.raw(), dst.raw(), workers);
}

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapAreaDensity(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const double> src,
                      GridSpan<DstTag, double> dst, core::Workers* workers = nullptr) {
    remapAreaDensityRaw(plan.forwardCsr(), src.raw(), dst.raw(), workers);
}

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapCapacityWeighted(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const double> srcCap,
                           GridSpan<SrcTag, const double> srcVal, GridSpan<DstTag, double> dstCap,
                           GridSpan<DstTag, double> dstVal, core::Workers* workers = nullptr) {
    remapCapacityWeightedRaw(plan.forwardCsr(), srcCap.raw(), srcVal.raw(), dstCap.raw(), dstVal.raw(), workers);
}

template <SpatialGridTag CoarseTag, SpatialGridTag FineTag>
void prolongTangentWorkConserving(const TypedRemapPlan<CoarseTag, FineTag>& plan,
                                  GridSpan<CoarseTag, const geometry::Vec3> coarseVec,
                                  GridSpan<FineTag, geometry::Vec3> fineVec, core::Workers* workers = nullptr) {
    assert(plan.raw().srcIsCoarser != plan.isReversed);
    prolongTangentWorkConservingRaw(plan.raw(), coarseVec.raw(), fineVec.raw(), workers);
}

template <SpatialGridTag CoarseTag, SpatialGridTag FineTag>
void restrictTangentForceWorkConserving(const TypedRemapPlan<CoarseTag, FineTag>& plan,
                                        GridSpan<FineTag, const geometry::Vec3> fineForce,
                                        GridSpan<CoarseTag, geometry::Vec3> coarseForce,
                                        core::Workers* workers = nullptr) {
    assert(plan.raw().srcIsCoarser != plan.isReversed);
    restrictTangentForceWorkConservingRaw(plan.raw(), fineForce.raw(), coarseForce.raw(), workers);
}

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapTangentTensor(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const TangentTensor2D> src,
                        GridSpan<DstTag, TangentTensor2D> dst, core::Workers* workers = nullptr) {
    remapTangentTensorRaw(plan.raw(), !plan.isReversed, src.raw(), dst.raw(), workers);
}

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapAxialOrientation(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const AxialOrientation> src,
                           GridSpan<DstTag, AxialOrientation> dst, core::Workers* workers = nullptr) {
    remapAxialOrientationRaw(plan.raw(), !plan.isReversed, src.raw(), dst.raw(), workers);
}

template <std::size_t K, SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapVectorShares(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const double> srcWeight,
                       GridSpan<SrcTag, const std::array<double, K>> srcShares,
                       GridSpan<DstTag, double> dstWeight,
                       GridSpan<DstTag, std::array<double, K>> dstShares,
                       core::Workers* /*workers*/ = nullptr) {
    const auto& m = plan.forwardCsr();
    const auto srcW = srcWeight.raw();
    const auto srcS = srcShares.raw();
    auto dstW = dstWeight.raw();
    auto dstS = dstShares.raw();
    assert(int32_t(srcW.size()) == m.srcCells && int32_t(srcS.size()) == m.srcCells &&
           int32_t(dstW.size()) == m.dstCells && int32_t(dstS.size()) == m.dstCells);
    for (int32_t dstIdx = 0; dstIdx < m.dstCells; ++dstIdx) {
        std::array<double, K> acc{};
        double total = 0.0;
        for (int32_t k = m.rowOffsets[std::size_t(dstIdx)]; k < m.rowOffsets[std::size_t(dstIdx + 1)]; ++k) {
            const int32_t s = m.srcCols[std::size_t(k)];
            const double frac = m.srcAreaM2[std::size_t(s)] > 0.0
                ? (m.overlapAreaM2[std::size_t(k)] / m.srcAreaM2[std::size_t(s)]) : 0.0;
            const double contrib = frac * srcW[std::size_t(s)];
            total += contrib;
            for (std::size_t c = 0; c < K; ++c) acc[c] += contrib * srcS[std::size_t(s)][c];
        }
        dstW[std::size_t(dstIdx)] = total;
        if (total > 0.0) {
            const double inv = 1.0 / total;
            for (std::size_t c = 0; c < K; ++c) dstS[std::size_t(dstIdx)][c] = acc[c] * inv;
        } else {
            dstS[std::size_t(dstIdx)] = {};
        }
    }
}

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
void remapBoolCoverage(const TypedRemapPlan<SrcTag, DstTag>& plan, GridSpan<SrcTag, const uint8_t> srcFlag,
                       GridSpan<DstTag, BoolCoverage> dstCoverage, core::Workers* workers = nullptr) {
    remapBoolCoverageRaw(plan.forwardCsr(), srcFlag.raw(), dstCoverage.raw(), workers);
}

} // namespace derivean::grid
