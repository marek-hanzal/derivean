#pragma once

#include "horizon-envelope-pyramid/schema/CurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramid.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::horizonEnvelopePyramid {

// Build a watertight Band C curved spherical horizon ring mesh from innerSquareHalfExtentMeters (e.g. 60 km) to
// outerSquareHalfExtentMeters (e.g. 220+ km). When innerBoundaryElevationsMeters supplies 4 * innerEdgeSubdivisions
// elevations ordered North, East, South, West around the perimeter, inner seam vertices pin identically to Band B.
[[nodiscard]] CurvedHorizonRingMesh buildCurvedHorizonRingMesh(
    const HorizonEnvelopePyramid& pyramid, double innerSquareHalfExtentMeters, double outerSquareHalfExtentMeters,
    std::uint32_t innerEdgeSubdivisions, std::uint32_t radialRingCount,
    std::span<const double> innerBoundaryElevationsMeters = {});

} // namespace derivean::engine::horizonEnvelopePyramid
