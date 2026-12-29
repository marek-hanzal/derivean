#pragma once

#include "horizon-envelope-pyramid/schema/CurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramid.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <span>

namespace derivean::engine::horizonEnvelopePyramid {

// Evaluates chart planform coordinates (eastMeters, southMeters) on the North, East, South, West perimeter of a square
// ring centered at (centerEastMeters, centerSouthMeters) with half-width halfExtentMeters.
[[nodiscard]] inline glm::dvec2 evaluateHorizonSquarePerimeterPoint(double centerEastMeters, double centerSouthMeters,
                                                                    double halfExtentMeters,
                                                                    std::uint32_t perimeterIndex,
                                                                    std::uint32_t edgeSubdivisions) noexcept {
    const std::uint32_t sideIndex = perimeterIndex / edgeSubdivisions;
    const double edgeFraction =
        static_cast<double>(perimeterIndex % edgeSubdivisions) / static_cast<double>(edgeSubdivisions);
    const double signedOffsetMeters = (-1.0 + 2.0 * edgeFraction) * halfExtentMeters;
    if (sideIndex == 0U) {
        return {centerEastMeters + signedOffsetMeters, centerSouthMeters - halfExtentMeters};
    }
    if (sideIndex == 1U) {
        return {centerEastMeters + halfExtentMeters, centerSouthMeters + signedOffsetMeters};
    }
    if (sideIndex == 2U) {
        return {centerEastMeters - signedOffsetMeters, centerSouthMeters + halfExtentMeters};
    }
    return {centerEastMeters - halfExtentMeters, centerSouthMeters - signedOffsetMeters};
}

// Build a watertight Band C curved spherical horizon ring mesh from innerSquareHalfExtentMeters (e.g. 65,536 m) to
// outerSquareHalfExtentMeters (e.g. 262,144 m). When innerBoundaryElevationsMeters or outerBoundaryElevationsMeters
// supplies 4 * innerEdgeSubdivisions elevations ordered North, East, South, West around the perimeter, those seam
// vertices pin identically to Band B and far static heightfield rings.
[[nodiscard]] CurvedHorizonRingMesh buildCurvedHorizonRingMesh(
    const HorizonEnvelopePyramid& pyramid, double innerSquareHalfExtentMeters, double outerSquareHalfExtentMeters,
    std::uint32_t innerEdgeSubdivisions, std::uint32_t radialRingCount,
    std::span<const double> innerBoundaryElevationsMeters = {},
    std::span<const double> outerBoundaryElevationsMeters = {});

} // namespace derivean::engine::horizonEnvelopePyramid
