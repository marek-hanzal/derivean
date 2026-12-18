#pragma once

#include "history/schema/CarrierReference.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Maps any unit surface direction onto its canonical camera-independent non-overlapping cube-sphere tile key.
[[nodiscard]] WorldSurfaceFlowTileKey quantizeWorldSurfaceFlowTileKey(
    std::uint64_t sourceRunIdentity, std::uint64_t sourceMatterRevision, glm::dvec3 unitDirection,
    double planetRadiusMeters, double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Computes the unit sphere direction at fractional coordinates (horizontalFraction, verticalFraction) in [0, 1]^2
// within a canonical cube-sphere world tile.
[[nodiscard]] glm::dvec3 computeWorldSurfaceFlowTileDirectionAtFractions(
    const WorldSurfaceFlowTileKey& tileKey, double horizontalFraction, double verticalFraction,
    double planetRadiusMeters, double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Reconstructs the fixed world-space unit center direction of a quantized cube-sphere tile.
[[nodiscard]] glm::dvec3 computeWorldSurfaceFlowTileCenterDirection(
    const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Computes the exact unit sphere direction of cell (row, column) inside a canonical cube-sphere tile.
[[nodiscard]] glm::dvec3 computeWorldSurfaceFlowTileCellDirection(
    const WorldSurfaceFlowTileKey& tileKey, std::uint32_t row, std::uint32_t column, std::uint32_t gridSideCells,
    double planetRadiusMeters, double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Projects a unit world surface direction into fractional [0, 1) coordinates within tileKey on its cube face.
[[nodiscard]] bool projectDirectionOntoWorldSurfaceFlowTile(
    const WorldSurfaceFlowTileKey& tileKey, glm::dvec3 unitDirection, double planetRadiusMeters,
    double& horizontalFractionOut, double& verticalFractionOut,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Builds a deterministic orthonormal world tangent frame aligned with the tile's cube-face lattice axes.
void buildCanonicalWorldTileTangentFrame(const WorldSurfaceFlowTileKey& tileKey, glm::dvec3 centerDirectionUnit,
                                         glm::dvec3& eastAxisUnitOut, glm::dvec3& southAxisUnitOut) noexcept;

// Reads the canonical unit normal, horizontal (+east), and vertical (+south) basis axes of cubeFaceIndex in [0, 5].
void readCubeFaceBasisAxes(std::uint8_t cubeFaceIndex, glm::dvec3& normalAxisOut, glm::dvec3& horizontalAxisOut,
                           glm::dvec3& verticalAxisOut) noexcept;

// Builds a deterministic orthonormal world tangent frame (east, south) purely from a sphere direction.
void buildCanonicalLocalTangentFrame(glm::dvec3 centerDirectionUnit, glm::dvec3& eastAxisUnitOut,
                                     glm::dvec3& southAxisUnitOut) noexcept;

// Builds a permanent concrete SurfaceTile CarrierReference from a world unit direction and planet radius.
[[nodiscard]] inline simulation::history::CarrierReference makeSurfaceTileCarrierReference(
    glm::dvec3 unitDirection, double planetRadiusMeters, std::uint32_t hostCellIndex = 0U,
    std::uint32_t speciesIndex = 0U,
    simulation::history::CarrierKind carrierKind = simulation::history::CarrierKind::SurfaceTile) noexcept {
    const WorldSurfaceFlowTileKey tileKey = quantizeWorldSurfaceFlowTileKey(0U, 0U, unitDirection, planetRadiusMeters);
    return simulation::history::CarrierReference{
        .carrierKind = carrierKind,
        .surfaceTileFaceIndex = tileKey.cubeFaceIndex,
        .localIndex = hostCellIndex,
        .speciesIndex = speciesIndex,
        .surfaceTileHorizontalIndex = static_cast<std::int32_t>(tileKey.tileHorizontalIndex),
        .surfaceTileVerticalIndex = static_cast<std::int32_t>(tileKey.tileVerticalIndex),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
