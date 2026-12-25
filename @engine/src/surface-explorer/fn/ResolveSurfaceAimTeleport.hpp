#pragma once

#include "surface-explorer/schema/SurfaceAimTeleportDestination.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <optional>

namespace derivean::engine::surfaceExplorer {

// Resolves a geometry-driven camera-ray surface hit and safe landing elevation for 3D aim-teleport.
[[nodiscard]] std::optional<SurfaceAimTeleportDestination> resolveSurfaceAimTeleport(const SurfaceExplorer& explorer,
                                                                                     const SurfaceRelief* relief,
                                                                                     double radiusMeters) noexcept;

} // namespace derivean::engine::surfaceExplorer
