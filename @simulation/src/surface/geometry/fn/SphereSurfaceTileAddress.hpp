#pragma once

#include "surface/geometry/type/SphereSurfaceEdge.hpp"
#include "surface/geometry/type/SphereSurfaceTileSample.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::surface {

std::optional<SphereSurfaceTileSample> sphereSurfaceCellTileSample(
    SphereSurfaceFaceCoordinate cell, std::uint32_t tilesPerFace
) noexcept;

// A shared vertex uses its lowest incident face and, at interior tile seams, the lower tile on each axis.
std::optional<SphereSurfaceTileSample> sphereSurfaceVertexTileSample(
    SphereSurfaceFaceCoordinate vertex, std::uint32_t tilesPerFace
) noexcept;

// Both ordered vertices use the same tile anchor, so a GPU chord retains the local displacement.
std::optional<std::array<SphereSurfaceTileSample, 2>> sphereSurfaceEdgeTileSamples(
    SphereSurfaceEdge edge, std::uint32_t tilesPerFace
) noexcept;

} // namespace derivean::simulation::surface
