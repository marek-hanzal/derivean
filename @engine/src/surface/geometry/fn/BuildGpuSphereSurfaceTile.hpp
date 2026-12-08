#pragma once

#include "surface/geometry/type/GpuSphereSurfaceTile.hpp"
#include "surface/geometry/type/SphereSurfaceTileKey.hpp"

#include <optional>

namespace derivean::engine::gpu {

std::optional<GpuSphereSurfaceTile> buildGpuSphereSurfaceTile(
    simulation::surface::SphereSurfaceTileKey key, std::uint32_t tilesPerFace
) noexcept;

} // namespace derivean::engine::gpu
