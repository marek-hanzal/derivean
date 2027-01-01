#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/schema/CachedMeshletRingPlacement.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletBuildUniforms.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::render::gpuMeshlets {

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
    std::uint32_t firstDirtyMeshletIndex = gpuTerrainMeshletTotalCount;
    std::uint32_t lastDirtyMeshletEnd = 0U;

    for (std::uint32_t ringIndex = 0U; ringIndex < gpuTerrainMeshletRingCount; ++ringIndex) {
        const std::uint32_t ringMeshletCount =
            (ringIndex == 0U) ? gpuTerrainMeshletRingZeroCount : gpuTerrainMeshletOuterRingCount;
        const double meshletEdge = edgeMetersPerRing[ringIndex];
        const double originWest = snappedCenterEast[ringIndex] - static_cast<double>(halfGrid) * meshletEdge;
        const double originNorth = snappedCenterSouth[ringIndex] - static_cast<double>(halfGrid) * meshletEdge;
        std::uint32_t holeMinimumX = 0U;
        std::uint32_t holeMinimumZ = 0U;
        std::uint32_t holeMaximumX = 0U;
        std::uint32_t holeMaximumZ = 0U;
        if (ringIndex > 0U) {
            const auto offsetX = static_cast<std::int32_t>(
                std::llround((snappedCenterEast[ringIndex - 1U] - snappedCenterEast[ringIndex]) / meshletEdge));
            const auto offsetZ = static_cast<std::int32_t>(
                std::llround((snappedCenterSouth[ringIndex - 1U] - snappedCenterSouth[ringIndex]) / meshletEdge));
            holeMinimumX = static_cast<std::uint32_t>(halfGrid - quarterGrid + offsetX);
            holeMinimumZ = static_cast<std::uint32_t>(halfGrid - quarterGrid + offsetZ);
            holeMaximumX = holeMinimumX + gpuTerrainMeshletInnerHoleSide;
            holeMaximumZ = holeMinimumZ + gpuTerrainMeshletInnerHoleSide;
        }

        // Check whether any underlying ColumnContextClipmap ring covering this meshlet ring had dirty cell uploads.
        const double ringHalfExtent = static_cast<double>(halfGrid) * meshletEdge;
        bool clipmapOverlapDirty = false;
        if (dirtyClipmapRingMask != 0U) {
            for (std::uint32_t clipmapRing = 0U; clipmapRing < terrain::sparseSdf::sparseSdfClipmapRingCount;
                 ++clipmapRing) {
                if ((dirtyClipmapRingMask & (1U << clipmapRing)) == 0U) {
                    continue;
                }
                const double clipmapHalfExtent =
                    0.5 * static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingSide) *
                    static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[clipmapRing]);
                const double innerHalfExtent = ringIndex > 0U ? (0.5 * ringHalfExtent) : 0.0;
                if (clipmapHalfExtent >= innerHalfExtent * 0.85 &&
                    (clipmapRing + 1U == terrain::sparseSdf::sparseSdfClipmapRingCount ||
                     static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[clipmapRing]) <=
                         ringHalfExtent)) {
                    clipmapOverlapDirty = true;
                    break;
                }
            }
        }

        CachedMeshletRingPlacement& cached = cachedPlacementsInOut[ringIndex];
        const bool placementChanged = forceFullRebuild || !cached.initialized ||
                                      cached.originWestMeters != originWest ||
                                      cached.originNorthMeters != originNorth || cached.holeMinimumX != holeMinimumX ||
                                      cached.holeMinimumZ != holeMinimumZ || cached.holeMaximumX != holeMaximumX ||
                                      cached.holeMaximumZ != holeMaximumZ || clipmapOverlapDirty;
        if (placementChanged) {
            dirtyRingMask |= (1U << ringIndex);
            firstDirtyMeshletIndex = std::min(firstDirtyMeshletIndex, meshletOffset);
            lastDirtyMeshletEnd = std::max(lastDirtyMeshletEnd, meshletOffset + ringMeshletCount);
            cached = CachedMeshletRingPlacement{
                .originWestMeters = originWest,
                .originNorthMeters = originNorth,
                .holeMinimumX = holeMinimumX,
                .holeMinimumZ = holeMinimumZ,
                .holeMaximumX = holeMaximumX,
                .holeMaximumZ = holeMaximumZ,
                .initialized = true,
            };
        }

        buildUniforms.rings[ringIndex] = GpuTerrainMeshletRingConfiguration{
            .originChartEdgeAndFirstMeshlet =
                {
                    static_cast<float>(originWest),
                    static_cast<float>(originNorth),
                    static_cast<float>(meshletEdge),
                    std::bit_cast<float>(meshletOffset),
                },
            .holeBoundsMeshlets = {holeMinimumX, holeMinimumZ, holeMaximumX, holeMaximumZ},
        };
        meshletOffset += ringMeshletCount;
    }

    const std::uint32_t dispatchFirstMeshlet = (dirtyRingMask != 0U) ? firstDirtyMeshletIndex : 0U;
    const std::uint32_t dispatchMeshletCount = (dirtyRingMask != 0U && lastDirtyMeshletEnd > firstDirtyMeshletIndex)
                                                   ? (lastDirtyMeshletEnd - firstDirtyMeshletIndex)
                                                   : 0U;
    buildUniforms.dirtyRingMaskAndCounts = {
        dirtyRingMask,
        gpuTerrainMeshletTotalCount,
        gpuTerrainMeshletRingCount,
        dispatchFirstMeshlet,
    };
    buildUniforms.planetRadiusAndReserved.y = std::bit_cast<float>(dispatchMeshletCount);
    return buildUniforms;
}

} // namespace derivean::render::gpuMeshlets
