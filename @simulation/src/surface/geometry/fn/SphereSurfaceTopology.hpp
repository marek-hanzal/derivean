#pragma once

#include "surface/geometry/type/SphereSurfaceEdge.hpp"
#include "surface/geometry/type/SphereSurfaceFaceSide.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::surface {

// cellsPerFace is the grid width in cells. Ring zero is the first row inside each face.
std::optional<SphereSurfaceFaceCoordinate> crossSphereSurfaceCellRing(
    std::uint32_t cubeFaceIndex, SphereSurfaceFaceSide side, std::uint64_t alongSide,
    std::uint64_t inwardRing, std::uint64_t cellsPerFace
) noexcept;

std::optional<SphereSurfaceFaceCoordinate> canonicalSphereSurfaceVertex(
    SphereSurfaceFaceCoordinate vertex, std::uint64_t cellsPerFace
) noexcept;

// Input vertices are neighboring lattice points represented on the same face.
std::optional<SphereSurfaceEdge> canonicalSphereSurfaceEdge(
    SphereSurfaceFaceCoordinate firstVertex, SphereSurfaceFaceCoordinate secondVertex, std::uint64_t cellsPerFace
) noexcept;

// First is the owner-face cell at a seam, or the cell with the lower perpendicular coordinate within a face.
std::optional<std::array<SphereSurfaceFaceCoordinate, 2>> sphereSurfaceEdgeCells(
    SphereSurfaceEdge edge, std::uint64_t cellsPerFace
) noexcept;

} // namespace derivean::simulation::surface
