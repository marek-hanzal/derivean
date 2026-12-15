#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Maps any unit surface direction onto its canonical camera-independent cube-sphere tile key.
[[nodiscard]] WorldSurfaceFlowTileKey quantizeWorldSurfaceFlowTileKey(
    std::uint64_t sourceRunIdentity, std::uint64_t sourceMatterRevision, glm::dvec3 unitDirection,
    double planetRadiusMeters, double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Reconstructs the fixed world-space unit center direction of a quantized cube-sphere tile.
[[nodiscard]] glm::dvec3 computeWorldSurfaceFlowTileCenterDirection(
    const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Builds a deterministic orthonormal world tangent frame (east, south) purely from a sphere direction.
void buildCanonicalLocalTangentFrame(glm::dvec3 centerDirectionUnit, glm::dvec3& eastAxisUnitOut,
                                     glm::dvec3& southAxisUnitOut) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
