#pragma once

#include "math/type/Vector3Double.hpp"
#include "surface/geometry/type/SphereSurfaceFaceCoordinate.hpp"

#include <optional>

namespace derivean::simulation::surface {

// The projection's angular roundoff band gives near-seam directions to the
// lowest incident face and snaps near-boundary chart angles to the lattice.
std::optional<SphereSurfaceFaceCoordinate> locateSphereSurfaceCell(
    const math::Vector3Double& earthFixedDirection, std::uint32_t tilesPerFace
) noexcept;

} // namespace derivean::simulation::surface
