#pragma once

#include "surface-relief/schema/WarpedVoronoiPlateHit.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

// Evaluates a deterministic 3D domain-warped Voronoi cell boundary distance and per-cell scalar attributes in
// world-fixed spherical coordinates (used by solidified cooling-plate joints and floating sea-ice floes).
[[nodiscard]] WarpedVoronoiPlateHit evaluateWarpedVoronoiPlate3d(const glm::dvec3& worldMeters, double cellSizeMeters,
                                                                 std::uint64_t seed) noexcept;

} // namespace derivean::engine::surfaceExplorer::detail
