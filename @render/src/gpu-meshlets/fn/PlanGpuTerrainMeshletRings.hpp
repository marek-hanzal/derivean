#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletSchemas.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::render::gpuMeshlets {

struct CachedMeshletRingPlacement {
    double originWestMeters = 0.0;
    double originNorthMeters = 0.0;
    std::uint32_t holeMinimumX = 0U;
    std::uint32_t holeMinimumZ = 0U;
    std::uint32_t holeMaximumX = 0U;
    std::uint32_t holeMaximumZ = 0U;
    bool initialized = false;
};

// Plans 13 concentric world-snapped nested meshlet rings with exact integer parent-ring hole alignment (zero overlap,
// zero cracks, zero vertex swimming) and computes the minimal dirtyRingBitmask of rings needing GPU re-synthesis.
[[nodiscard]] inline GpuTerrainMeshletBuildUniforms planGpuTerrainMeshletRings(
    glm::dvec2 observerChartMeters, double planetRadiusMeters, bool forceFullRebuild,
    std::uint32_t dirtyClipmapRingMask,
    std::array<CachedMeshletRingPlacement, gpuTerrainMeshletRingCount>& cachedPlacementsInOut) noexcept {
    GpuTerrainMeshletBuildUniforms buildUniforms{};
    buildUniforms.planetRadiusAndReserved = {static_cast<float>(planetRadiusMeters), 0.0f, 0.0f, 0.0f};

    std::array<double, gpuTerrainMeshletRingCount> snappedCenterEast{};
    std::array<double, gpuTerrainMeshletRingCount> snappedCenterSouth{};
    std::array<double, gpuTerrainMeshletRingCount> edgeMetersPerRing{};
    for (std::uint32_t ringIndex = 0U; ringIndex < gpuTerrainMeshletRingCount; ++ringIndex) {
        const double meshletEdge =
            static_cast<double>(gpuTerrainMeshletBaseEdgeMeters) * static_cast<double>(1ULL << ringIndex);
        edgeMetersPerRing[ringIndex] = meshletEdge;
        // Snap center to 2 * meshletEdge (= Ring r+1 meshlet edge) so Ring r fits cleanly inside Ring r+1's grid!
        const double snapStep = 2.0 * meshletEdge;
        snappedCenterEast[ringIndex] = std::round(observerChartMeters.x / snapStep) * snapStep;
        snappedCenterSouth[ringIndex] = std::round(observerChartMeters.y / snapStep) * snapStep;
    }

    const std::int32_t halfGrid = static_cast<std::int32_t>(gpuTerrainMeshletRingGridSide / 2U);
    const std::int32_t quarterGrid = static_cast<std::int32_t>(gpuTerrainMeshletInnerHoleSide / 2U);
    std::uint32_t dirtyRingMask = 0U;
    std::uint32_t meshletOffset = 0U;

    for (std::uint32_t ringIndex = 0U; ringIndex < gpuTerrainMeshletRingCount; ++ringIndex) {
        const double meshletEdge = edgeMetersPerRing[ringIndex];
        const double originWest = snappedCenterEast[ringIndex] - static_cast<double>(halfGrid) * meshletEdge;
        const double originNorth = snappedCenterSouth[ringIndex] - static_cast<double>(halfGrid) * meshletEdge;
        std::uint32_t holeMinX = 0U;
        std::uint32_t holeMinZ = 0U;
        std::uint32_t holeMaxX = 0U;
        std::uint32_t holeMaxZ = 0U;
        if (ringIndex > 0U) {
            const auto offsetX = static_cast<std::int32_t>(
                std::llround((snappedCenterEast[ringIndex - 1U] - snappedCenterEast[ringIndex]) / meshletEdge));
            const auto offsetZ = static_cast<std::int32_t>(
                std::llround((snappedCenterSouth[ringIndex - 1U] - snappedCenterSouth[ringIndex]) / meshletEdge));
            holeMinX = static_cast<std::uint32_t>(halfGrid - quarterGrid + offsetX);
            holeMinZ = static_cast<std::uint32_t>(halfGrid - quarterGrid + offsetZ);
            holeMaxX = holeMinX + gpuTerrainMeshletInnerHoleSide;
            holeMaxZ = holeMinZ + gpuTerrainMeshletInnerHoleSide;
        }

        // Check whether any underlying ColumnContextClipmap ring covering this meshlet ring had dirty cell uploads.
        const double ringHalfExtent = static_cast<double>(halfGrid) * meshletEdge;
        bool clipmapOverlapDirty = false;
        if (dirtyClipmapRingMask != 0U) {
            for (std::uint32_t clipRing = 0U; clipRing < sparseSdf::sparseSdfClipmapRingCount; ++clipRing) {
                if ((dirtyClipmapRingMask & (1U << clipRing)) == 0U) {
                    continue;
                }
                const double clipHalfExtent =
                    0.5 * static_cast<double>(sparseSdf::sparseSdfClipmapRingSide) *
                    static_cast<double>(sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[clipRing]);
                const double innerHalfExtent = ringIndex > 0U ? (0.5 * ringHalfExtent) : 0.0;
                if (clipHalfExtent >= innerHalfExtent * 0.85 &&
                    (clipRing + 1U == sparseSdf::sparseSdfClipmapRingCount ||
                     static_cast<double>(sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[clipRing]) <=
                         ringHalfExtent)) {
                    clipmapOverlapDirty = true;
                    break;
                }
            }
        }

        CachedMeshletRingPlacement& cached = cachedPlacementsInOut[ringIndex];
        const bool placementChanged = forceFullRebuild || !cached.initialized ||
                                      cached.originWestMeters != originWest ||
                                      cached.originNorthMeters != originNorth || cached.holeMinimumX != holeMinX ||
                                      cached.holeMinimumZ != holeMinZ || cached.holeMaximumX != holeMaxX ||
                                      cached.holeMaximumZ != holeMaxZ || clipmapOverlapDirty;
        if (placementChanged) {
            dirtyRingMask |= (1U << ringIndex);
            cached = CachedMeshletRingPlacement{
                .originWestMeters = originWest,
                .originNorthMeters = originNorth,
                .holeMinimumX = holeMinX,
                .holeMinimumZ = holeMinZ,
                .holeMaximumX = holeMaxX,
                .holeMaximumZ = holeMaxZ,
                .initialized = true,
            };
        }

        buildUniforms.rings[ringIndex] = GpuTerrainMeshletRingConfig{
            .originChartEdgeAndFirstMeshlet =
                {
                    static_cast<float>(originWest),
                    static_cast<float>(originNorth),
                    static_cast<float>(meshletEdge),
                    std::bit_cast<float>(meshletOffset),
                },
            .holeBoundsMeshlets = {holeMinX, holeMinZ, holeMaxX, holeMaxZ},
        };
        meshletOffset += (ringIndex == 0U) ? gpuTerrainMeshletRingZeroCount : gpuTerrainMeshletOuterRingCount;
    }

    buildUniforms.dirtyRingMaskAndCounts = {
        dirtyRingMask,
        gpuTerrainMeshletTotalCount,
        gpuTerrainMeshletRingCount,
        0U,
    };
    return buildUniforms;
}

} // namespace derivean::render::gpuMeshlets
