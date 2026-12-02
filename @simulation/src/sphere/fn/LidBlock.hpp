// Cohesive 2x2 tangent-block SIMD SpMV types (double LidRow + float32 LidRowF32) and deterministic block parallelization (398 lines).
#pragma once

#include "core/service/Workers.hpp"
#include "geometry/type/Vec3.hpp"
#include "sphere/type/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
#include <immintrin.h>
#endif

namespace derivean::sim {

struct TangentVector {
    double x{}, y{};
};

inline TangentVector operator+(TangentVector a, TangentVector b) { return {a.x + b.x, a.y + b.y}; }
inline TangentVector operator-(TangentVector a, TangentVector b) { return {a.x - b.x, a.y - b.y}; }
inline TangentVector operator*(TangentVector a, double k) { return {a.x * k, a.y * k}; }
inline double dot(TangentVector a, TangentVector b) { return a.x * b.x + a.y * b.y; }

struct TangentFrame {
    Vec3 x, y;
    TangentVector coordinates(Vec3 v) const { return {dot(v, x), dot(v, y)}; }
    Vec3 vector(TangentVector v) const { return x * v.x + y * v.y; }
};

struct Block2x2 {
    double xx{}, xy{}, yx{}, yy{};

    TangentVector apply(TangentVector v) const { return {xx * v.x + xy * v.y, yx * v.x + yy * v.y}; }
    TangentVector transpose(TangentVector v) const { return {xx * v.x + yx * v.y, xy * v.x + yy * v.y}; }
    void add(Block2x2 b) { xx += b.xx; xy += b.xy; yx += b.yx; yy += b.yy; }
    void addSym(Block2x2 b) {
        xx += b.xx + b.xx;
        const double off = b.xy + b.yx;
        xy += off;
        yx += off;
        yy += b.yy + b.yy;
    }
};

// Column-major 2x2 block: col0 = {c0x, c0y} = {a00, a10}, col1 = {c1x, c1y} = {a01, a11}.
// Maps directly to two 128-bit SIMD lanes (2 FMAs per 2x2 block-vector product).
struct ColBlock2x2 {
    double c0x{}, c0y{}, c1x{}, c1y{};

    static ColBlock2x2 fromNormal(const Block2x2& b) { return {b.xx, b.yx, b.xy, b.yy}; }
    static ColBlock2x2 fromTransposed(const Block2x2& b) { return {b.xx, b.xy, b.yx, b.yy}; }
};

// Contiguous 224-byte pre-transposed row for branch-free SpMV.
// Neighbor indices live in immutable multigrid.levelNbr[L] so assembly never writes them.
// Pentagonal vertices (degree 5) zero-pad slot 5 with neighbor 0 so every row runs 6 unrolled taps.
struct alignas(32) LidRow {
    ColBlock2x2 diag;
    std::array<ColBlock2x2, 6> off;
};
static_assert(sizeof(LidRow) == 224);

inline TangentVector applyLidRow(const LidRow& row, const std::array<int32_t, 6>& nbr,
                                 const TangentVector* __restrict u, int i) {
#if defined(__aarch64__)
    const float64x2_t ui = vld1q_f64(&u[i].x);
    float64x2_t acc = vmulq_laneq_f64(vld1q_f64(&row.diag.c0x), ui, 0);
    acc = vfmaq_laneq_f64(acc, vld1q_f64(&row.diag.c1x), ui, 1);
    for (int k = 0; k < 6; ++k) {
        const float64x2_t uj = vld1q_f64(&u[nbr[size_t(k)]].x);
        acc = vfmaq_laneq_f64(acc, vld1q_f64(&row.off[size_t(k)].c0x), uj, 0);
        acc = vfmaq_laneq_f64(acc, vld1q_f64(&row.off[size_t(k)].c1x), uj, 1);
    }
    TangentVector out;
    vst1q_f64(&out.x, acc);
    return out;
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    // Identical FMA rounding sequence to ARM64 NEON above (cross-platform determinism, docs/windows.md).
    __m128d acc = _mm_mul_pd(_mm_loadu_pd(&row.diag.c0x), _mm_load1_pd(&u[i].x));
    acc = _mm_fmadd_pd(_mm_loadu_pd(&row.diag.c1x), _mm_load1_pd(&u[i].y), acc);
    for (int k = 0; k < 6; ++k) {
        const TangentVector& uj = u[nbr[size_t(k)]];
        acc = _mm_fmadd_pd(_mm_loadu_pd(&row.off[size_t(k)].c0x), _mm_load1_pd(&uj.x), acc);
        acc = _mm_fmadd_pd(_mm_loadu_pd(&row.off[size_t(k)].c1x), _mm_load1_pd(&uj.y), acc);
    }
    TangentVector out;
    _mm_storeu_pd(&out.x, acc);
    return out;
#else
    double rx = std::fma(row.diag.c1x, u[i].y, row.diag.c0x * u[i].x);
    double ry = std::fma(row.diag.c1y, u[i].y, row.diag.c0y * u[i].x);
    for (int k = 0; k < 6; ++k) {
        const TangentVector uj = u[nbr[size_t(k)]];
        const ColBlock2x2& b = row.off[size_t(k)];
        rx = std::fma(b.c1x, uj.y, std::fma(b.c0x, uj.x, rx));
        ry = std::fma(b.c1y, uj.y, std::fma(b.c0y, uj.x, ry));
    }
    return {rx, ry};
#endif
}

// Interleaved 2-row double SpMV hiding FMA latency while preserving bit-identical per-row rounding.
inline void applyLidRow2(const LidRow& r0, const LidRow& r1,
                         const std::array<int32_t, 6>& n0, const std::array<int32_t, 6>& n1,
                         const TangentVector* __restrict u, int i0, int i1,
                         TangentVector& out0, TangentVector& out1) {
#if defined(__aarch64__)
    const float64x2_t u0 = vld1q_f64(&u[i0].x);
    const float64x2_t u1 = vld1q_f64(&u[i1].x);
    float64x2_t acc0 = vmulq_laneq_f64(vld1q_f64(&r0.diag.c0x), u0, 0);
    float64x2_t acc1 = vmulq_laneq_f64(vld1q_f64(&r1.diag.c0x), u1, 0);
    acc0 = vfmaq_laneq_f64(acc0, vld1q_f64(&r0.diag.c1x), u0, 1);
    acc1 = vfmaq_laneq_f64(acc1, vld1q_f64(&r1.diag.c1x), u1, 1);
    for (int k = 0; k < 6; ++k) {
        const float64x2_t uj0 = vld1q_f64(&u[n0[size_t(k)]].x);
        const float64x2_t uj1 = vld1q_f64(&u[n1[size_t(k)]].x);
        acc0 = vfmaq_laneq_f64(acc0, vld1q_f64(&r0.off[size_t(k)].c0x), uj0, 0);
        acc1 = vfmaq_laneq_f64(acc1, vld1q_f64(&r1.off[size_t(k)].c0x), uj1, 0);
        acc0 = vfmaq_laneq_f64(acc0, vld1q_f64(&r0.off[size_t(k)].c1x), uj0, 1);
        acc1 = vfmaq_laneq_f64(acc1, vld1q_f64(&r1.off[size_t(k)].c1x), uj1, 1);
    }
    vst1q_f64(&out0.x, acc0);
    vst1q_f64(&out1.x, acc1);
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    __m128d acc0 = _mm_mul_pd(_mm_loadu_pd(&r0.diag.c0x), _mm_load1_pd(&u[i0].x));
    __m128d acc1 = _mm_mul_pd(_mm_loadu_pd(&r1.diag.c0x), _mm_load1_pd(&u[i1].x));
    acc0 = _mm_fmadd_pd(_mm_loadu_pd(&r0.diag.c1x), _mm_load1_pd(&u[i0].y), acc0);
    acc1 = _mm_fmadd_pd(_mm_loadu_pd(&r1.diag.c1x), _mm_load1_pd(&u[i1].y), acc1);
    for (int k = 0; k < 6; ++k) {
        const TangentVector& uj0 = u[n0[size_t(k)]];
        const TangentVector& uj1 = u[n1[size_t(k)]];
        acc0 = _mm_fmadd_pd(_mm_loadu_pd(&r0.off[size_t(k)].c0x), _mm_load1_pd(&uj0.x), acc0);
        acc1 = _mm_fmadd_pd(_mm_loadu_pd(&r1.off[size_t(k)].c0x), _mm_load1_pd(&uj1.x), acc1);
        acc0 = _mm_fmadd_pd(_mm_loadu_pd(&r0.off[size_t(k)].c1x), _mm_load1_pd(&uj0.y), acc0);
        acc1 = _mm_fmadd_pd(_mm_loadu_pd(&r1.off[size_t(k)].c1x), _mm_load1_pd(&uj1.y), acc1);
    }
    _mm_storeu_pd(&out0.x, acc0);
    _mm_storeu_pd(&out1.x, acc1);
#else
    out0 = applyLidRow(r0, n0, u, i0);
    out1 = applyLidRow(r1, n1, u, i1);
#endif
}

struct SymBlock2x2 {
    double xx{}, xy{}, yy{};
};

struct TangentVectorF32 {
    float x{}, y{};
};

inline TangentVectorF32 operator+(TangentVectorF32 a, TangentVectorF32 b) { return {a.x + b.x, a.y + b.y}; }
inline TangentVectorF32 operator-(TangentVectorF32 a, TangentVectorF32 b) { return {a.x - b.x, a.y - b.y}; }
inline TangentVectorF32 operator*(TangentVectorF32 a, float k) { return {a.x * k, a.y * k}; }

struct Block2x2F32 {
    float xx{}, xy{}, yx{}, yy{};

    static Block2x2F32 fromDouble(const Block2x2& b) {
        return {float(b.xx), float(b.xy), float(b.yx), float(b.yy)};
    }
    TangentVectorF32 apply(TangentVectorF32 v) const { return {xx * v.x + xy * v.y, yx * v.x + yy * v.y}; }
    TangentVectorF32 transpose(TangentVectorF32 v) const { return {xx * v.x + yx * v.y, xy * v.x + yy * v.y}; }
    void add(Block2x2F32 b) { xx += b.xx; xy += b.xy; yx += b.yx; yy += b.yy; }
    void addSym(Block2x2F32 b) {
        xx += b.xx + b.xx;
        const float off = b.xy + b.yx;
        xy += off;
        yx += off;
        yy += b.yy + b.yy;
    }
};

struct ColBlock2x2F32 {
    float c0x{}, c0y{}, c1x{}, c1y{};

    static ColBlock2x2F32 fromNormal(const Block2x2F32& b) { return {b.xx, b.yx, b.xy, b.yy}; }
    static ColBlock2x2F32 fromTransposed(const Block2x2F32& b) { return {b.xx, b.xy, b.yx, b.yy}; }
    static ColBlock2x2F32 fromNormal(const Block2x2& b) {
        return {float(b.xx), float(b.yx), float(b.xy), float(b.yy)};
    }
    static ColBlock2x2F32 fromTransposed(const Block2x2& b) {
        return {float(b.xx), float(b.xy), float(b.yx), float(b.yy)};
    }
    TangentVectorF32 apply(TangentVectorF32 v) const { return {c0x * v.x + c1x * v.y, c0y * v.x + c1y * v.y}; }
};

// Contiguous 112-byte float32 row for mixed-precision SPD GMG V-cycle (invDiag stored separately
// so pre-smooth step 1 streams 16 B/cell and residual SpMV skips diagonal inverses).
// Neighbor indices live in immutable levelNbr[l] on the hierarchy so rebuilds never copy them.
struct alignas(16) LidRowF32 {
    ColBlock2x2F32 diag;
    std::array<ColBlock2x2F32, 6> off;
};
static_assert(sizeof(LidRowF32) == 112);

inline TangentVectorF32 applyLidRowF32(const LidRowF32& row, const std::array<int32_t, 6>& nbr,
                                       const TangentVectorF32* __restrict u, int i) {
#if defined(__aarch64__)
    const float32x2_t ui = vld1_f32(&u[i].x);
    float32x2_t acc = vmul_lane_f32(vld1_f32(&row.diag.c0x), ui, 0);
    acc = vfma_lane_f32(acc, vld1_f32(&row.diag.c1x), ui, 1);
    for (int k = 0; k < 6; ++k) {
        const float32x2_t uj = vld1_f32(&u[nbr[size_t(k)]].x);
        acc = vfma_lane_f32(acc, vld1_f32(&row.off[size_t(k)].c0x), uj, 0);
        acc = vfma_lane_f32(acc, vld1_f32(&row.off[size_t(k)].c1x), uj, 1);
    }
    TangentVectorF32 out;
    vst1_f32(&out.x, acc);
    return out;
#else
    float rx = std::fmaf(row.diag.c1x, u[i].y, row.diag.c0x * u[i].x);
    float ry = std::fmaf(row.diag.c1y, u[i].y, row.diag.c0y * u[i].x);
    for (int k = 0; k < 6; ++k) {
        const TangentVectorF32 uj = u[nbr[size_t(k)]];
        const ColBlock2x2F32& b = row.off[size_t(k)];
        rx = std::fmaf(b.c1x, uj.y, std::fmaf(b.c0x, uj.x, rx));
        ry = std::fmaf(b.c1y, uj.y, std::fmaf(b.c0y, uj.x, ry));
    }
    return {rx, ry};
#endif
}

// 4-row SIMD float32 SpMV (2x 128-bit NEON / 2x 128-bit AVX2+FMA) preserving exact per-lane FMA order.
inline void applyLidRowF32_4(const LidRowF32* __restrict rows,
                             const std::array<int32_t, 6>* __restrict nbrs,
                             const TangentVectorF32* __restrict u, int i,
                             TangentVectorF32* __restrict out) {
#if defined(__aarch64__)
    const LidRowF32& r0 = rows[i];
    const LidRowF32& r1 = rows[i + 1];
    const LidRowF32& r2 = rows[i + 2];
    const LidRowF32& r3 = rows[i + 3];
    const auto& n0 = nbrs[i];
    const auto& n1 = nbrs[i + 1];
    const auto& n2 = nbrs[i + 2];
    const auto& n3 = nbrs[i + 3];
    const float32x4_t ui01 = vld1q_f32(&u[i].x);
    const float32x4_t ui23 = vld1q_f32(&u[i + 2].x);
    float32x4_t acc01 = vmulq_f32(vcombine_f32(vld1_f32(&r0.diag.c0x), vld1_f32(&r1.diag.c0x)),
                                  vtrn1q_f32(ui01, ui01));
    float32x4_t acc23 = vmulq_f32(vcombine_f32(vld1_f32(&r2.diag.c0x), vld1_f32(&r3.diag.c0x)),
                                  vtrn1q_f32(ui23, ui23));
    acc01 = vfmaq_f32(acc01, vcombine_f32(vld1_f32(&r0.diag.c1x), vld1_f32(&r1.diag.c1x)),
                      vtrn2q_f32(ui01, ui01));
    acc23 = vfmaq_f32(acc23, vcombine_f32(vld1_f32(&r2.diag.c1x), vld1_f32(&r3.diag.c1x)),
                      vtrn2q_f32(ui23, ui23));
    for (int k = 0; k < 6; ++k) {
        const float32x4_t uj01 = vcombine_f32(vld1_f32(&u[n0[size_t(k)]].x), vld1_f32(&u[n1[size_t(k)]].x));
        const float32x4_t uj23 = vcombine_f32(vld1_f32(&u[n2[size_t(k)]].x), vld1_f32(&u[n3[size_t(k)]].x));
        acc01 = vfmaq_f32(acc01, vcombine_f32(vld1_f32(&r0.off[size_t(k)].c0x), vld1_f32(&r1.off[size_t(k)].c0x)),
                          vtrn1q_f32(uj01, uj01));
        acc23 = vfmaq_f32(acc23, vcombine_f32(vld1_f32(&r2.off[size_t(k)].c0x), vld1_f32(&r3.off[size_t(k)].c0x)),
                          vtrn1q_f32(uj23, uj23));
        acc01 = vfmaq_f32(acc01, vcombine_f32(vld1_f32(&r0.off[size_t(k)].c1x), vld1_f32(&r1.off[size_t(k)].c1x)),
                          vtrn2q_f32(uj01, uj01));
        acc23 = vfmaq_f32(acc23, vcombine_f32(vld1_f32(&r2.off[size_t(k)].c1x), vld1_f32(&r3.off[size_t(k)].c1x)),
                          vtrn2q_f32(uj23, uj23));
    }
    vst1q_f32(&out[0].x, acc01);
    vst1q_f32(&out[2].x, acc23);
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    const auto loadPair = [](const float* a, const float* b) -> __m128 {
        return _mm_castsi128_ps(_mm_unpacklo_epi64(_mm_loadu_si64(a), _mm_loadu_si64(b)));
    };
    const LidRowF32& r0 = rows[i];
    const LidRowF32& r1 = rows[i + 1];
    const LidRowF32& r2 = rows[i + 2];
    const LidRowF32& r3 = rows[i + 3];
    const auto& n0 = nbrs[i];
    const auto& n1 = nbrs[i + 1];
    const auto& n2 = nbrs[i + 2];
    const auto& n3 = nbrs[i + 3];
    const __m128 ui01 = _mm_loadu_ps(&u[i].x);
    const __m128 ui23 = _mm_loadu_ps(&u[i + 2].x);
    __m128 acc01 = _mm_mul_ps(loadPair(&r0.diag.c0x, &r1.diag.c0x), _mm_moveldup_ps(ui01));
    __m128 acc23 = _mm_mul_ps(loadPair(&r2.diag.c0x, &r3.diag.c0x), _mm_moveldup_ps(ui23));
    acc01 = _mm_fmadd_ps(loadPair(&r0.diag.c1x, &r1.diag.c1x), _mm_movehdup_ps(ui01), acc01);
    acc23 = _mm_fmadd_ps(loadPair(&r2.diag.c1x, &r3.diag.c1x), _mm_movehdup_ps(ui23), acc23);
    for (int k = 0; k < 6; ++k) {
        const __m128 uj01 = loadPair(&u[n0[size_t(k)]].x, &u[n1[size_t(k)]].x);
        const __m128 uj23 = loadPair(&u[n2[size_t(k)]].x, &u[n3[size_t(k)]].x);
        acc01 = _mm_fmadd_ps(loadPair(&r0.off[size_t(k)].c0x, &r1.off[size_t(k)].c0x), _mm_moveldup_ps(uj01), acc01);
        acc23 = _mm_fmadd_ps(loadPair(&r2.off[size_t(k)].c0x, &r3.off[size_t(k)].c0x), _mm_moveldup_ps(uj23), acc23);
        acc01 = _mm_fmadd_ps(loadPair(&r0.off[size_t(k)].c1x, &r1.off[size_t(k)].c1x), _mm_movehdup_ps(uj01), acc01);
        acc23 = _mm_fmadd_ps(loadPair(&r2.off[size_t(k)].c1x, &r3.off[size_t(k)].c1x), _mm_movehdup_ps(uj23), acc23);
    }
    _mm_storeu_ps(&out[0].x, acc01);
    _mm_storeu_ps(&out[2].x, acc23);
#else
    for (int r = 0; r < 4; ++r)
        out[r] = applyLidRowF32(rows[i + r], nbrs[i + r], u, i + r);
#endif
}

inline Block2x2 transposeBlock(Block2x2 a) { return {a.xx, a.yx, a.xy, a.yy}; }
inline Block2x2F32 transposeBlockF32(Block2x2F32 a) { return {a.xx, a.yx, a.xy, a.yy}; }

inline Block2x2 mulBlock(Block2x2 a, Block2x2 b) {
    return {a.xx * b.xx + a.xy * b.yx, a.xx * b.xy + a.xy * b.yy,
            a.yx * b.xx + a.yy * b.yx, a.yx * b.xy + a.yy * b.yy};
}

inline Block2x2F32 mulBlockF32(Block2x2F32 a, Block2x2F32 b) {
    return {a.xx * b.xx + a.xy * b.yx, a.xx * b.xy + a.xy * b.yy,
            a.yx * b.xx + a.yy * b.yx, a.yx * b.xy + a.yy * b.yy};
}

// A^T * B
inline Block2x2 mulBlockTL(Block2x2 a, Block2x2 b) {
    return {a.xx * b.xx + a.yx * b.yx, a.xx * b.xy + a.yx * b.yy,
            a.xy * b.xx + a.yy * b.yx, a.xy * b.xy + a.yy * b.yy};
}

inline Block2x2F32 mulBlockTLF32(Block2x2F32 a, Block2x2F32 b) {
    return {a.xx * b.xx + a.yx * b.yx, a.xx * b.xy + a.yx * b.yy,
            a.xy * b.xx + a.yy * b.yx, a.xy * b.xy + a.yy * b.yy};
}

inline Block2x2 invertBlock(Block2x2 d) {
    const double det = d.xx * d.yy - d.xy * d.yx;
    const double invDet = 1.0 / det;
    return {d.yy * invDet, -d.xy * invDet, -d.yx * invDet, d.xx * invDet};
}

// Always compute the 2x2 determinant in double and guard degenerate blocks against non-positive/NaN det.
inline ColBlock2x2F32 invertBlockToColF32(Block2x2 d) {
    const double symOff = 0.5 * (d.xy + d.yx);
    const double det = d.xx * d.yy - symOff * symOff;
    if (!(det > 0.0) || !std::isfinite(det)) {
        const float ix = (d.xx > 0.0 && std::isfinite(d.xx)) ? float(1.0 / d.xx) : 0.0f;
        const float iy = (d.yy > 0.0 && std::isfinite(d.yy)) ? float(1.0 / d.yy) : 0.0f;
        return {ix, 0.0f, 0.0f, iy};
    }
    const double invDet = 1.0 / det;
    const float off = float(-symOff * invDet);
    return {float(d.yy * invDet), off, off, float(d.xx * invDet)};
}

inline constexpr int LidItemsPerBlock = 512;

// Use 256-item blocks on L5 (10,242 cells -> 41 blocks instead of 21) to eliminate the 2:1 tail
// across 16 cores while keeping 512-item blocks (80 blocks = 5 x 16) on L6 (40,962 cells).
inline int lidBlockSize(int items) { return items <= 16384 ? 256 : LidItemsPerBlock; }

inline int lidBlockCount(int items) {
    const int bs = lidBlockSize(items);
    return (items + bs - 1) / bs;
}

template<class Work>
inline void forLidBlocks(int count, Workers* workers, const Work& work) {
    const int bs = lidBlockSize(count);
    const int blocks = (count + bs - 1) / bs;
    const auto range = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            const int first = block * bs;
            work(block, first, std::min(first + bs, count));
        }
    };
    if (workers && blocks > 1) workers->parallelFor(blocks, range);
    else range(0, blocks);
}

inline void buildLidRowsF32(const IcoGrid& grid, std::span<const Block2x2> diag,
                            std::span<const Block2x2> edges, std::vector<LidRowF32>& rows,
                            std::vector<ColBlock2x2F32>& invDiag, Workers* workers) {
    rows.resize(size_t(grid.cells));
    invDiag.resize(size_t(grid.cells));
    Workers* rowWorkers = grid.cells >= 2048 ? workers : nullptr;
    forLidBlocks(grid.cells, rowWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            LidRowF32& row = rows[size_t(i)];
            const Block2x2& d = diag[size_t(i)];
            row.diag = ColBlock2x2F32::fromNormal(d);
            invDiag[size_t(i)] = invertBlockToColF32(d);
            const uint8_t deg = grid.degree[size_t(i)];
            const auto& nbrs = grid.neighbors[size_t(i)];
            const auto& cEdges = grid.cellEdges[size_t(i)];
            for (int k = 0; k < deg; ++k) {
                const int j = nbrs[k];
                const Block2x2& e = edges[size_t(cEdges[k])];
                row.off[size_t(k)] = (i < j) ? ColBlock2x2F32::fromNormal(e) : ColBlock2x2F32::fromTransposed(e);
            }
            for (int k = deg; k < 6; ++k) row.off[size_t(k)] = {};
        }
    });
}

} // namespace derivean::sim
