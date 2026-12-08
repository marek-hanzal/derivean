#include "surface/geometry/fn/SphereSurfaceGrid.hpp"
#include "surface/geometry/constant/SphereSurfaceFaceFrames.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numbers>

namespace derivean::simulation::surface {

namespace {
constexpr unsigned kTileCoordinateBits = 26;
constexpr std::uint64_t kTileCoordinateMask = (1ULL << kTileCoordinateBits) - 1ULL;
}

std::optional<std::uint32_t> computeSphereSurfaceTilesPerFace(double planetRadiusMeters) noexcept {
    if (!std::isfinite(planetRadiusMeters) || planetRadiusMeters <= 0.0) {
        return std::nullopt;
    }
    constexpr double targetCellLengthMeters = 0.125;
    const double level = std::log2(planetRadiusMeters) +
        std::log2(std::sqrt(2.0 * std::numbers::pi / 3.0) / (kSphereSurfaceCellsPerTile * targetCellLengthMeters));
    return 1U << static_cast<unsigned>(std::clamp(std::round(level), 4.0, 26.0));
}

bool isSphereSurfaceTileResolution(std::uint32_t tilesPerFace) noexcept {
    return std::has_single_bit(tilesPerFace) &&
        tilesPerFace >= kSphereSurfaceMinimumTilesPerFace && tilesPerFace <= kSphereSurfaceMaximumTilesPerFace;
}

bool isSphereSurfaceTileKey(SphereSurfaceTileKey key, std::uint32_t tilesPerFace) noexcept {
    return isSphereSurfaceTileResolution(tilesPerFace) && key.cubeFaceIndex < kSphereSurfaceFaceFrames.size() &&
        key.tileCoordinateU < tilesPerFace && key.tileCoordinateV < tilesPerFace;
}

std::optional<std::uint64_t> encodeSphereSurfaceTileKey(SphereSurfaceTileKey key, std::uint32_t tilesPerFace) noexcept {
    if (!isSphereSurfaceTileKey(key, tilesPerFace)) {
        return std::nullopt;
    }
    return (std::uint64_t{key.cubeFaceIndex} << (2U * kTileCoordinateBits)) |
        (std::uint64_t{key.tileCoordinateV} << kTileCoordinateBits) | key.tileCoordinateU;
}

std::optional<SphereSurfaceTileKey> decodeSphereSurfaceTileKey(std::uint64_t code, std::uint32_t tilesPerFace) noexcept {
    const std::uint64_t cubeFaceIndex = code >> (2U * kTileCoordinateBits);
    if (cubeFaceIndex >= kSphereSurfaceFaceFrames.size()) {
        return std::nullopt;
    }
    const SphereSurfaceTileKey key{
        static_cast<std::uint32_t>(code & kTileCoordinateMask),
        static_cast<std::uint32_t>((code >> kTileCoordinateBits) & kTileCoordinateMask),
        static_cast<std::uint32_t>(cubeFaceIndex),
    };
    return isSphereSurfaceTileKey(key, tilesPerFace) ? std::optional{key} : std::nullopt;
}

} // namespace derivean::simulation::surface
