#pragma once

#include "core/service/Workers.hpp"
#include "geometry/type/Vec3.hpp"
#include "sphere/type/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
#include <immintrin.h>
#else
#include <cmath>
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

// Contiguous 256-byte (4 cache lines) pre-transposed row for branch-free SpMV.
// Pentagonal vertices (degree 5) zero-pad slot 5 with neighbor 0 so every row runs 6 unrolled taps.
struct alignas(64) LidRow {
    ColBlock2x2 diag;
    std::array<ColBlock2x2, 6> off;
    std::array<int32_t, 6> nbr;
};

inline TangentVector applyLidRow(const LidRow& row, const TangentVector* __restrict u, int i) {
#if defined(__aarch64__)
    const float64x2_t ui = vld1q_f64(&u[i].x);
    float64x2_t acc = vmulq_laneq_f64(vld1q_f64(&row.diag.c0x), ui, 0);
    acc = vfmaq_laneq_f64(acc, vld1q_f64(&row.diag.c1x), ui, 1);
    for (int k = 0; k < 6; ++k) {
        const float64x2_t uj = vld1q_f64(&u[row.nbr[k]].x);
        acc = vfmaq_laneq_f64(acc, vld1q_f64(&row.off[k].c0x), uj, 0);
        acc = vfmaq_laneq_f64(acc, vld1q_f64(&row.off[k].c1x), uj, 1);
    }
    TangentVector out;
    vst1q_f64(&out.x, acc);
    return out;
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    // Identical FMA rounding sequence to ARM64 NEON above (cross-platform determinism, docs/windows.md).
    __m128d acc = _mm_mul_pd(_mm_loadu_pd(&row.diag.c0x), _mm_load1_pd(&u[i].x));
    acc = _mm_fmadd_pd(_mm_loadu_pd(&row.diag.c1x), _mm_load1_pd(&u[i].y), acc);
    for (int k = 0; k < 6; ++k) {
        const TangentVector& uj = u[row.nbr[k]];
        acc = _mm_fmadd_pd(_mm_loadu_pd(&row.off[k].c0x), _mm_load1_pd(&uj.x), acc);
        acc = _mm_fmadd_pd(_mm_loadu_pd(&row.off[k].c1x), _mm_load1_pd(&uj.y), acc);
    }
    TangentVector out;
    _mm_storeu_pd(&out.x, acc);
    return out;
#else
    double rx = std::fma(row.diag.c1x, u[i].y, row.diag.c0x * u[i].x);
    double ry = std::fma(row.diag.c1y, u[i].y, row.diag.c0y * u[i].x);
    for (int k = 0; k < 6; ++k) {
        const TangentVector uj = u[row.nbr[k]];
        const ColBlock2x2& b = row.off[k];
        rx = std::fma(b.c1x, uj.y, std::fma(b.c0x, uj.x, rx));
        ry = std::fma(b.c1y, uj.y, std::fma(b.c0y, uj.x, ry));
    }
    return {rx, ry};
#endif
}

inline Block2x2 transposeBlock(Block2x2 a) { return {a.xx, a.yx, a.xy, a.yy}; }

inline Block2x2 mulBlock(Block2x2 a, Block2x2 b) {
    return {a.xx * b.xx + a.xy * b.yx, a.xx * b.xy + a.xy * b.yy,
            a.yx * b.xx + a.yy * b.yx, a.yx * b.xy + a.yy * b.yy};
}

// A^T * B
inline Block2x2 mulBlockTL(Block2x2 a, Block2x2 b) {
    return {a.xx * b.xx + a.yx * b.yx, a.xx * b.xy + a.yx * b.yy,
            a.xy * b.xx + a.yy * b.yx, a.xy * b.xy + a.yy * b.yy};
}

inline Block2x2 invertBlock(Block2x2 d) {
    const double det = d.xx * d.yy - d.xy * d.yx;
    const double invDet = 1.0 / det;
    return {d.yy * invDet, -d.xy * invDet, -d.yx * invDet, d.xx * invDet};
}

inline constexpr int LidItemsPerBlock = 2048;

inline int lidBlockCount(int items) { return (items + LidItemsPerBlock - 1) / LidItemsPerBlock; }

template<class Work>
inline void forLidBlocks(int count, Workers* workers, const Work& work) {
    const int blocks = lidBlockCount(count);
    const auto range = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            const int first = block * LidItemsPerBlock;
            work(block, first, std::min(first + LidItemsPerBlock, count));
        }
    };
    if (workers && blocks > 1) workers->parallelFor(blocks, range);
    else range(0, blocks);
}

inline void buildLidRows(const IcoGrid& grid, std::span<const Block2x2> diag,
                         std::span<const Block2x2> edges, std::vector<LidRow>& rows,
                         Workers* workers) {
    rows.resize(size_t(grid.cells));
    Workers* rowWorkers = grid.cells >= 8192 ? workers : nullptr;
    forLidBlocks(grid.cells, rowWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            LidRow& row = rows[size_t(i)];
            row.diag = ColBlock2x2::fromNormal(diag[size_t(i)]);
            const uint8_t deg = grid.degree[size_t(i)];
            const auto& nbrs = grid.neighbors[size_t(i)];
            const auto& cEdges = grid.cellEdges[size_t(i)];
            for (int k = 0; k < deg; ++k) {
                const int j = nbrs[k];
                const Block2x2& e = edges[size_t(cEdges[k])];
                row.nbr[size_t(k)] = j;
                row.off[size_t(k)] = (i < j) ? ColBlock2x2::fromNormal(e) : ColBlock2x2::fromTransposed(e);
            }
            for (int k = deg; k < 6; ++k) {
                row.nbr[size_t(k)] = 0;
                row.off[size_t(k)] = {};
            }
        }
    });
}

} // namespace derivean::sim
