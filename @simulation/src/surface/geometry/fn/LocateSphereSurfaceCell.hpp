#pragma once

#include "math/type/Vector3Double.hpp"
#include "surface/geometry/type/SphereSurfaceFaceCoordinate.hpp"

#include <optional>

namespace derivean::simulation::surface {

// Exact chart ties select the lowest incident face. Lattice boundaries use the
// increasing cell index within the projection's angular roundoff band.
std::optional<SphereSurfaceFaceCoordinate> locateSphereSurfaceCell(
    const math::Vector3Double& earthFixedDirection, std::uint32_t tilesPerFace
) noexcept;

} // namespace derivean::simulation::surface
