#pragma once

#include "geometry/constant/Sphere.hpp"

#include <compare>
#include <cstdint>

namespace derivean::geometry {

// Equiangular cubed-sphere coordinate on one of the six S2 cube faces (Ronchi, Iacono & Paolucci 1996,
// doi:10.1006/jcph.1996.0047). Interior face coordinates lie in [-1, 1]^2; apron coordinates may
// extend smoothly outside [-1, 1] across face edges and corners.
struct FaceXiEta {
    uint8_t face{};
    double xi{};
    double eta{};
    constexpr bool operator==(const FaceXiEta&) const noexcept = default;
};

// Equiangular bounds of a cubed-sphere quadtree tile on its owning face.
struct TileBounds {
    double xiMin{};
    double xiMax{};
    double etaMin{};
    double etaMax{};
    constexpr bool operator==(const TileBounds&) const noexcept = default;
};

// Deterministic cubed-sphere quadtree tile identifier: face in [0, 5], level in [0, MaxLevel],
// and face-local cell coordinates (ix, iz) in [0, 2^level - 1].
struct TileKey {
    uint8_t face{};
    uint8_t level{};
    uint32_t ix{};
    uint32_t iz{};

    constexpr bool operator==(const TileKey&) const noexcept = default;
    constexpr auto operator<=>(const TileKey&) const noexcept = default;
};

inline constexpr bool isValidTileKey(TileKey key) noexcept {
    if (key.face >= uint8_t(FaceCount) || key.level > uint8_t(MaxLevel)) return false;
    const uint32_t side = 1u << key.level;
    return key.ix < side && key.iz < side;
}

// Morton-interleaved 64-bit tile key following GeometryVersion = 1 (Morton 1966; Sphere.hpp):
// bits 63..61 = face, bits 60..(61 - 2*level) = interleaved (ix, iz) coarsest-first,
// bit (60 - 2*level) = sentinel 1, lower bits = 0.
inline constexpr uint64_t packTileKey(TileKey key) noexcept {
    if (!isValidTileKey(key)) return 0ULL;
    uint64_t raw = uint64_t(key.face) << 61;
    for (uint8_t k = 0; k < key.level; ++k) {
        const uint8_t srcBit = uint8_t(key.level - 1u - k);
        const uint64_t bx = (uint64_t(key.ix) >> srcBit) & 1ULL;
        const uint64_t bz = (uint64_t(key.iz) >> srcBit) & 1ULL;
        raw |= bx << (60u - 2u * k);
        raw |= bz << (59u - 2u * k);
    }
    raw |= 1ULL << (60u - 2u * key.level);
    return raw;
}

inline constexpr TileKey unpackTileKey(uint64_t raw) noexcept {
    const uint8_t face = uint8_t(raw >> 61);
    const uint64_t body = raw & ((1ULL << 61) - 1ULL);
    if (face >= uint8_t(FaceCount) || body == 0ULL) return {uint8_t(FaceCount), 0u, 0u, 0u};
    uint8_t tz = 0u;
    uint64_t scan = body;
    while ((scan & 1ULL) == 0ULL) {
        scan >>= 1;
        ++tz;
    }
    if (tz > 60u || ((60u - tz) & 1u) != 0u) return {uint8_t(FaceCount), 0u, 0u, 0u};
    const uint8_t lvl = uint8_t((60u - tz) / 2u);
    uint32_t ix = 0u;
    uint32_t iz = 0u;
    for (uint8_t k = 0; k < lvl; ++k) {
        const uint8_t dstBit = uint8_t(lvl - 1u - k);
        const uint32_t bx = uint32_t((raw >> (60u - 2u * k)) & 1ULL);
        const uint32_t bz = uint32_t((raw >> (59u - 2u * k)) & 1ULL);
        ix |= bx << dstBit;
        iz |= bz << dstBit;
    }
    return {face, lvl, ix, iz};
}

struct TileKeyHash {
    size_t operator()(TileKey key) const noexcept {
        uint64_t x = packTileKey(key);
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ULL;
        return size_t(x ^ (x >> 33));
    }
};

} // namespace derivean::geometry
