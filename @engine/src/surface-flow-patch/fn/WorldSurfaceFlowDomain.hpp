#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/FixedSurfaceFlowTileKeyBuffer.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamDescriptor.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Returns the bitmask bit for one cardinal border side (West=1, East=2, North=4, South=8).
[[nodiscard]] constexpr std::uint8_t tileBorderMaskBit(TileBorderSide borderSide) noexcept {
    return static_cast<std::uint8_t>(1U << static_cast<std::uint8_t>(borderSide));
}

// Maps border side and slot in [0, gridSideCells - 1] onto the border cell's (row, column) coordinates.
constexpr void borderCellRowColumn(TileBorderSide borderSide, std::uint32_t slot, std::uint32_t gridSideCells,
                                   std::uint32_t& rowOut, std::uint32_t& columnOut) noexcept {
    switch (borderSide) {
    case TileBorderSide::West:
        rowOut = slot;
        columnOut = 0U;
        return;
    case TileBorderSide::East:
        rowOut = slot;
        columnOut = gridSideCells - 1U;
        return;
    case TileBorderSide::North:
        rowOut = 0U;
        columnOut = slot;
        return;
    case TileBorderSide::South:
        rowOut = gridSideCells - 1U;
        columnOut = slot;
        return;
    }
}

// Maximum canonical horizontal/vertical tile index |index| reached on each cube face for planetRadiusMeters.
[[nodiscard]] std::int64_t maximumCubeFaceTileIndex(
    double planetRadiusMeters, double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Resolves the complete sorted canonical world-fixed coupled domain containing tileKey:
// - Cube-face interiors: non-overlapping 3 x 3 same-face tile domains centered on (0, 0).
// - Cube-edge boundaries: canonical 2-tile cross-face coupled seam pairs across all twelve cube edges.
// - Cube corners: canonical 3-tile cross-face coupled corner triples at all eight cube corners.
// Forms a strict equivalence partition of the entire cube-sphere independent of camera trajectory.
// Zero-allocation variant returning the sorted canonical domain tile keys in a fixed stack buffer.
[[nodiscard]] FixedSurfaceFlowTileKeyBuffer resolveCanonicalDomainTileKeysFixed(
    const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

[[nodiscard]] std::vector<WorldSurfaceFlowTileKey> resolveCanonicalDomainTileKeys(
    const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters);

// Returns the unique canonical domain identity key (smallest WorldSurfaceFlowTileKey in tileKey's domain).
[[nodiscard]] WorldSurfaceFlowTileKey canonicalDomainIdentityKey(
    const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Returns true iff firstKey and secondKey belong to the exact same canonical world-fixed coupled domain.
[[nodiscard]] bool areTilesInSameCanonicalDomain(
    const WorldSurfaceFlowTileKey& firstKey, const WorldSurfaceFlowTileKey& secondKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Cross-cube-face neighbor mapping across one boundary border of a canonical cube-sphere tile.
struct CrossFaceNeighborMapping {
    WorldSurfaceFlowTileKey neighborKey{};
    TileBorderSide neighborBorderSide = TileBorderSide::West;
    bool reverseSecondTileSlotOrder = false;
    glm::dvec3 outwardNormalAxis{0.0, 0.0, 0.0};
};

// Resolves the exact neighboring tile across a cube-face edge border of tileKey.
[[nodiscard]] CrossFaceNeighborMapping resolveCrossFaceBorderNeighbor(const WorldSurfaceFlowTileKey& tileKey,
                                                                      TileBorderSide borderSide,
                                                                      std::int64_t maximumIndex) noexcept;

// Resolves the exact cardinal neighboring tile across borderSide of tileKey (same-face or cross-cube-face).
[[nodiscard]] WorldSurfaceFlowTileKey resolveCardinalNeighborTileKey(
    const WorldSurfaceFlowTileKey& tileKey, TileBorderSide borderSide, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Resolves the exact shared border seam geometry and orientation between two ordered neighboring tiles
// (firstKey < secondKey), supporting both same-face cardinal seams and rotated cross-cube-face seams.
[[nodiscard]] std::optional<WorldSurfaceFlowSeamDescriptor> resolveSharedTileSeamDescriptor(
    const WorldSurfaceFlowTileKey& firstKey, const WorldSurfaceFlowTileKey& secondKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
