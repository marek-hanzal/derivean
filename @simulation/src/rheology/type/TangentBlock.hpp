#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>

namespace derivean::rheology {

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

} // namespace derivean::rheology
