#pragma once

#include "surface/geometry/type/SphereSurfaceTileKey.hpp"

#include <optional>

namespace derivean::simulation::surface {

#include "surface/geometry/constant/SphereSurfaceLayout.inc"
inline constexpr std::uint32_t kSphereSurfaceCellsPerTile = DERIVEAN_SPHERE_SURFACE_CELLS_PER_TILE;
#undef DERIVEAN_SPHERE_SURFACE_CELLS_PER_TILE
inline constexpr std::uint32_t kSphereSurfaceMinimumTilesPerFace = 1U << 4U;
inline constexpr std::uint32_t kSphereSurfaceMaximumTilesPerFace = 1U << 26U;

std::optional<std::uint32_t> computeSphereSurfaceTilesPerFace(double planetRadiusMeters) noexcept;
bool isSphereSurfaceTileResolution(std::uint32_t tilesPerFace) noexcept;
bool isSphereSurfaceTileKey(SphereSurfaceTileKey key, std::uint32_t tilesPerFace) noexcept;
std::optional<std::uint64_t> encodeSphereSurfaceTileKey(SphereSurfaceTileKey key, std::uint32_t tilesPerFace) noexcept;
std::optional<SphereSurfaceTileKey> decodeSphereSurfaceTileKey(std::uint64_t code, std::uint32_t tilesPerFace) noexcept;

} // namespace derivean::simulation::surface
