#pragma once
#include "material-geometry/schema/BoundaryPlane.hpp"
#include "matter-exposure/schema/ExposedMatterSurface.hpp"
#include <span>

namespace derivean::world {
[[nodiscard]] ExposedMatterSurface subtractCoveredFace(std::uint32_t point, const BoundaryPlane& boundary,
                                                       SpaceBox bounds, std::size_t heightAxis, double inwardHeight,
                                                       SpaceBox region,
                                                       std::span<const BoundaryPlane* const> oppositeFaces);
[[nodiscard]] bool hasSharedFaceArea(const BoundaryPlane& first, const BoundaryPlane& second, std::size_t heightAxis,
                                     SpaceBox box);
[[nodiscard]] double preciseHeightAbove(const ExposedMatterSurface& surface, Vector3Double pointMeters);
[[nodiscard]] double preciseEdgeValue(const ExposedMatterSurface& surface, std::size_t edge, Vector3Double pointMeters);
[[nodiscard]] double preciseExposedArea(const ExposedMatterSurface& surface, SpaceBox box);
} // namespace derivean::world
