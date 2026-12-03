// Cohesive 2x2 tangent-block SIMD SpMV types (double LidRow + AoSoA-4 LidRow4F32) and deterministic block parallelization (395 lines).
#pragma once

#include "core/service/Workers.hpp"
#include "geometry/type/Vec3.hpp"
#include "grid/type/IcoGrid.hpp"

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
    geometry::Vec3 x, y;
    TangentVector coordinates(geometry::Vec3 v) const { return {dot(v, x), dot(v, y)}; }
    geometry::Vec3 vector(TangentVector v) const { return x * v.x + y * v.y; }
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

// AoSoA-4 packed float32 row group (448 B, 64 B aligned) for contiguous NEON ldp / AVX2 256-bit
// loads without 64-bit gather shuffles. Tap 0 = diag, taps 1..6 = off[0..5].
// c0[t] = {r0.c0x, r0.c0y, r1.c0x, r1.c0y, r2.c0x, r2.c0y, r3.c0x, r3.c0y}
// c1[t] = {r0.c1x, r0.c1y, r1.c1x, r1.c1y, r2.c1x, r2.c1y, r3.c1x, r3.c1y}
struct alignas(64) LidRow4F32 {
    float c0[7][8]{};
    float c1[7][8]{};
};
static_assert(sizeof(LidRow4F32) == 448);

// Packed neighbor indices for 4 consecutive rows (96 B): idx[k][r] = neighbor k of row base+r.
struct alignas(16) LidNbr4 {
    int32_t idx[6][4]{};
};
static_assert(sizeof(LidNbr4) == 96);

inline void writeLidRow4Tap(LidRow4F32& grp, int tap, int lane, const ColBlock2x2F32& blk) {
    const int o = lane * 2;
    grp.c0[tap][o] = blk.c0x;
    grp.c0[tap][o + 1] = blk.c0y;
    grp.c1[tap][o] = blk.c1x;
    grp.c1[tap][o + 1] = blk.c1y;
}

inline void zeroLidRow4Tap(LidRow4F32& grp, int tap, int lane) {
    const int o = lane * 2;
    grp.c0[tap][o] = 0.0f;
    grp.c0[tap][o + 1] = 0.0f;
    grp.c1[tap][o] = 0.0f;
    grp.c1[tap][o + 1] = 0.0f;
}

// 4-row AoSoA-4 SIMD float32 SpMV (2x 128-bit NEON ldp / 1x 256-bit AVX2+FMA) preserving
// bit-identical per-lane FMA rounding order across ARM64 and Windows x64.
// Caller must pad `u` to at least ((n + 3) & ~3) elements so baseIdx + 3 is always in bounds.
inline void applyLidRow4F32(const LidRow4F32& row4, const LidNbr4& nbr4,
                            const TangentVectorF32* __restrict u, int baseIdx,
                            TangentVectorF32* __restrict out) {
#if defined(__aarch64__)
    const float32x4_t ui01 = vld1q_f32(&u[baseIdx].x);
    const float32x4_t ui23 = vld1q_f32(&u[baseIdx + 2].x);
    float32x4_t acc01 = vmulq_f32(vld1q_f32(&row4.c0[0][0]), vtrn1q_f32(ui01, ui01));
    float32x4_t acc23 = vmulq_f32(vld1q_f32(&row4.c0[0][4]), vtrn1q_f32(ui23, ui23));
    acc01 = vfmaq_f32(acc01, vld1q_f32(&row4.c1[0][0]), vtrn2q_f32(ui01, ui01));
    acc23 = vfmaq_f32(acc23, vld1q_f32(&row4.c1[0][4]), vtrn2q_f32(ui23, ui23));
    for (int k = 0; k < 6; ++k) {
        const int32_t* nk = nbr4.idx[k];
        const float32x4_t uj01 = vcombine_f32(vld1_f32(&u[nk[0]].x), vld1_f32(&u[nk[1]].x));
        const float32x4_t uj23 = vcombine_f32(vld1_f32(&u[nk[2]].x), vld1_f32(&u[nk[3]].x));
        acc01 = vfmaq_f32(acc01, vld1q_f32(&row4.c0[k + 1][0]), vtrn1q_f32(uj01, uj01));
        acc23 = vfmaq_f32(acc23, vld1q_f32(&row4.c0[k + 1][4]), vtrn1q_f32(uj23, uj23));
        acc01 = vfmaq_f32(acc01, vld1q_f32(&row4.c1[k + 1][0]), vtrn2q_f32(uj01, uj01));
        acc23 = vfmaq_f32(acc23, vld1q_f32(&row4.c1[k + 1][4]), vtrn2q_f32(uj23, uj23));
    }
    vst1q_f32(&out[0].x, acc01);
    vst1q_f32(&out[2].x, acc23);
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    const __m256 ui = _mm256_loadu_ps(&u[baseIdx].x);
    __m256 acc = _mm256_mul_ps(_mm256_load_ps(&row4.c0[0][0]), _mm256_moveldup_ps(ui));
    acc = _mm256_fmadd_ps(_mm256_load_ps(&row4.c1[0][0]), _mm256_movehdup_ps(ui), acc);
    for (int k = 0; k < 6; ++k) {
        const int32_t* nk = nbr4.idx[k];
        const __m128 lo = _mm_castsi128_ps(_mm_unpacklo_epi64(_mm_loadu_si64(&u[nk[0]].x), _mm_loadu_si64(&u[nk[1]].x)));
        const __m128 hi = _mm_castsi128_ps(_mm_unpacklo_epi64(_mm_loadu_si64(&u[nk[2]].x), _mm_loadu_si64(&u[nk[3]].x)));
        const __m256 uj = _mm256_insertf128_ps(_mm256_castps128_ps256(lo), hi, 1);
        acc = _mm256_fmadd_ps(_mm256_load_ps(&row4.c0[k + 1][0]), _mm256_moveldup_ps(uj), acc);
        acc = _mm256_fmadd_ps(_mm256_load_ps(&row4.c1[k + 1][0]), _mm256_movehdup_ps(uj), acc);
    }
    _mm256_storeu_ps(&out[0].x, acc);
#else
    for (int r = 0; r < 4; ++r) {
        const int o = r * 2;
        const TangentVectorF32 ui = u[baseIdx + r];
        float rx = std::fmaf(row4.c1[0][o], ui.y, row4.c0[0][o] * ui.x);
        float ry = std::fmaf(row4.c1[0][o + 1], ui.y, row4.c0[0][o + 1] * ui.x);
        for (int k = 0; k < 6; ++k) {
            const TangentVectorF32 uj = u[nbr4.idx[k][r]];
            rx = std::fmaf(row4.c1[k + 1][o], uj.y, std::fmaf(row4.c0[k + 1][o], uj.x, rx));
            ry = std::fmaf(row4.c1[k + 1][o + 1], uj.y, std::fmaf(row4.c0[k + 1][o + 1], uj.x, ry));
        }
        out[r] = {rx, ry};
    }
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
static_assert(LidItemsPerBlock % 4 == 0);

// Use 256-item blocks on authoritative L5 (10,242 cells -> 41 blocks instead of 21) to eliminate the 2:1 tail
// across 16 cores, scaling up to 512-item blocks for larger diagnostic meshes (>16,384 cells).
// Both block sizes are multiples of 4 so AoSoA-4 LidRow4F32 groups never span block boundaries.
inline int lidBlockSize(int items) { return items <= 16384 ? 256 : LidItemsPerBlock; }

inline int lidBlockCount(int items) {
    const int bs = lidBlockSize(items);
    return (items + bs - 1) / bs;
}

template<class Work>
inline void forLidBlocks(int count, core::Workers* workers, const Work& work) {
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

// Static L2-resident block partition for persistent-team solves (`Workers::runTeam`).
// Keeps identical block indices to `forLidBlocks` for bit-exact block reductions.
template<class Work>
inline void forLidBlocksTeam(int count, int tid, int teamSize, const Work& work) {
    const int bs = lidBlockSize(count);
    const int blocks = (count + bs - 1) / bs;
    const int b0 = (blocks * tid) / teamSize;
    const int b1 = (blocks * (tid + 1)) / teamSize;
    for (int block = b0; block < b1; ++block) {
        const int first = block * bs;
        work(block, first, std::min(first + bs, count));
    }
}

inline void buildLidRows4F32(const grid::IcoGrid& grid, std::span<const Block2x2> diag,
                             std::span<const Block2x2> edges, std::vector<LidRow4F32>& rows4,
                             std::vector<ColBlock2x2F32>& invDiag, core::Workers* workers) {
    const size_t groups = size_t((grid.cells + 3) / 4);
    rows4.resize(groups);
    if (groups > 0 && (grid.cells & 3) != 0) rows4.back() = {};
    invDiag.resize(size_t(grid.cells));
    core::Workers* rowWorkers = grid.cells >= 2048 ? workers : nullptr;
    forLidBlocks(grid.cells, rowWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            LidRow4F32& grp = rows4[size_t(i >> 2)];
            const int lane = i & 3;
            const Block2x2& d = diag[size_t(i)];
            writeLidRow4Tap(grp, 0, lane, ColBlock2x2F32::fromNormal(d));
            invDiag[size_t(i)] = invertBlockToColF32(d);
            const uint8_t deg = grid.degree[size_t(i)];
            const auto& nbrs = grid.neighbors[size_t(i)];
            const auto& cEdges = grid.cellEdges[size_t(i)];
            for (int k = 0; k < deg; ++k) {
                const int j = nbrs[k];
                const Block2x2& e = edges[size_t(cEdges[k])];
                writeLidRow4Tap(grp, k + 1, lane,
                                (i < j) ? ColBlock2x2F32::fromNormal(e) : ColBlock2x2F32::fromTransposed(e));
            }
            for (int k = deg; k < 6; ++k) zeroLidRow4Tap(grp, k + 1, lane);
        }
    });
}

} // namespace derivean::sim
