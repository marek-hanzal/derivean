#pragma once

#include "surface-explorer/schema/SurfaceAimTeleportDestination.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Relocates the explorer chart frame to unitDirection while preserving heading, pitch, and flight mode.
[[nodiscard]] SurfaceExplorer relocateSurfaceAimExplorer(const SurfaceExplorer& explorer, glm::dvec3 unitDirection,
                                                         double radiusMeters, const SurfaceRelief* relief,
                                                         bool forceReferenceReanchor) noexcept;

// Resolves local support elevation (ground, water surface, and active rock formations) and safe target altitude.
[[nodiscard]] SurfaceAimTeleportDestination finalizeSurfaceAimTeleportDestination(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::dvec3 hitDirectionUnit,
    double sampledSupportMeters, double solidBedMeters, double rayHitDistanceMeters,
    std::uint32_t& hintTriangleIndexInOut) noexcept;

// Applies a resolved aim-teleport destination, resetting velocities and landing state safely.
[[nodiscard]] SurfaceExplorer applySurfaceAimTeleport(const SurfaceExplorer& explorer,
                                                      const SurfaceAimTeleportDestination& destination,
                                                      double radiusMeters,
                                                      const SurfaceRelief* relief = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
