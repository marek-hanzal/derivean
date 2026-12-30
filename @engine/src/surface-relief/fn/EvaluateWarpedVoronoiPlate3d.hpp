#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct WarpedVoronoiPlateHit {
    double edgeDistanceMeters;
    double plateThicknessBias;
    double widthModulation;
    double surfaceRoughness;
};

// Evaluates a deterministic 3D domain-warped Voronoi cell boundary distance and per-cell scalar attributes in
// world-fixed spherical coordinates (used by solidified flood-basalt joints and floating sea-ice floes).
[[nodiscard]] WarpedVoronoiPlateHit evaluateWarpedVoronoiPlate3d(const glm::dvec3& worldMeters, double cellSizeMeters,
                                                                 std::uint64_t seed) noexcept;

} // namespace derivean::engine::surfaceExplorer::detail
