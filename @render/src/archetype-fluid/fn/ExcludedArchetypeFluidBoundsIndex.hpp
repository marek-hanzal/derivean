#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <unordered_set>

namespace derivean::render::archetypeFluid::detail {

using ExcludedFluidBoundsSet = std::unordered_set<ArchetypeFluidBoundsKey, ArchetypeFluidBoundsKeyHash>;

[[nodiscard]] constexpr std::int32_t snapExcludedFluidCoordinateDown(std::int32_t coordinateMeters,
                                                                     std::int32_t edgeMeters) noexcept {
    const std::int32_t remainder = coordinateMeters % edgeMeters;
    return remainder < 0 ? (coordinateMeters - remainder - edgeMeters) : (coordinateMeters - remainder);
}

// O(1) spatial hash index for solid-terrain opaque fluid exclusion:
// - allOpaqueBounds (Band A covered chunks) excludes both opaque molten crust and consolidated sea-ice fluid overlays.
// - moltenOpaqueBounds (Band A union Band B covered chunks) excludes opaque molten fluid overlays everywhere solid
//   Band A or Band B already draws authoritative molten silicate crust while keeping translucent water and Band B sea
//   ice intact.
struct ExcludedArchetypeFluidBoundsIndex {
    ExcludedFluidBoundsSet allOpaqueBounds;
    ExcludedFluidBoundsSet moltenOpaqueBounds;

    void clear() noexcept {
        allOpaqueBounds.clear();
        moltenOpaqueBounds.clear();
    }

    void rebuild(std::span<const glm::ivec3> allOpaqueExcludedTileBounds,
                 std::span<const glm::ivec3> moltenOpaqueExcludedTileBounds) {
        allOpaqueBounds.clear();
        moltenOpaqueBounds.clear();
        allOpaqueBounds.reserve(allOpaqueExcludedTileBounds.size() * 2U + 16U);
        moltenOpaqueBounds.reserve((allOpaqueExcludedTileBounds.size() + moltenOpaqueExcludedTileBounds.size()) * 2U +
                                   16U);
        for (const glm::ivec3& bounds : allOpaqueExcludedTileBounds) {
            if (bounds.z > 0) {
                const ArchetypeFluidBoundsKey boundsKey{bounds.x, bounds.y, bounds.z};
                allOpaqueBounds.insert(boundsKey);
                moltenOpaqueBounds.insert(boundsKey);
            }
        }
        for (const glm::ivec3& bounds : moltenOpaqueExcludedTileBounds) {
            if (bounds.z > 0) {
                moltenOpaqueBounds.insert(ArchetypeFluidBoundsKey{bounds.x, bounds.y, bounds.z});
            }
        }
    }

    [[nodiscard]] bool empty() const noexcept {
        return allOpaqueBounds.empty() && moltenOpaqueBounds.empty();
    }

    [[nodiscard]] static bool isCoveredBySubdividedDescendants(const ArchetypeFluidBoundsKey& bounds,
                                                               const ExcludedFluidBoundsSet& coveredSet,
                                                               int remainingDepth) noexcept {
        if (remainingDepth <= 0 || bounds.edgeMeters < 2 * engine::surfaceExplorer::smallestSurfaceChunkMeters) {
            return false;
        }
        const std::int32_t childEdgeMeters = bounds.edgeMeters / 2;
        const std::array<ArchetypeFluidBoundsKey, 4U> children{{
            {bounds.westMeters, bounds.northMeters, childEdgeMeters},
            {bounds.westMeters + childEdgeMeters, bounds.northMeters, childEdgeMeters},
            {bounds.westMeters, bounds.northMeters + childEdgeMeters, childEdgeMeters},
            {bounds.westMeters + childEdgeMeters, bounds.northMeters + childEdgeMeters, childEdgeMeters},
        }};
        for (const ArchetypeFluidBoundsKey& childBounds : children) {
            if (coveredSet.contains(childBounds)) {
                continue;
            }
            if (!isCoveredBySubdividedDescendants(childBounds, coveredSet, remainingDepth - 1)) {
                return false;
            }
        }
        return true;
    }

    [[nodiscard]] static bool isBoundsCoveredBySet(const ArchetypeFluidBoundsKey& bounds,
                                                   const ExcludedFluidBoundsSet& coveredSet) noexcept {
        if (coveredSet.empty() || bounds.edgeMeters <= 0) {
            return false;
        }
        if (coveredSet.contains(bounds)) {
            return true;
        }
        std::int32_t ancestorEdgeMeters = bounds.edgeMeters;
        while (ancestorEdgeMeters < engine::surfaceExplorer::maximumSurfaceChunkEdgeMeters) {
            ancestorEdgeMeters *= 2;
            const ArchetypeFluidBoundsKey ancestorBounds{
                .westMeters = snapExcludedFluidCoordinateDown(bounds.westMeters, ancestorEdgeMeters),
                .northMeters = snapExcludedFluidCoordinateDown(bounds.northMeters, ancestorEdgeMeters),
                .edgeMeters = ancestorEdgeMeters,
            };
            if (coveredSet.contains(ancestorBounds)) {
                return true;
            }
        }
        return isCoveredBySubdividedDescendants(bounds, coveredSet, 3);
    }

    [[nodiscard]] bool isOpaqueTileExcluded(const ArchetypeFluidBoundsKey& bounds,
                                            const CompiledArchetypeFluidTile& tile) const noexcept {
        if (tile.passKind != ArchetypeFluidPassKind::Opaque) {
            return false;
        }
        if (tile.maximumMeltFraction > archetypeFluidOpaqueMeltThreshold) {
            return isBoundsCoveredBySet(bounds, moltenOpaqueBounds);
        }
        return isBoundsCoveredBySet(bounds, allOpaqueBounds);
    }
};

} // namespace derivean::render::archetypeFluid::detail
