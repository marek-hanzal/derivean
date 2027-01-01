#pragma once

#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/schema/GpuFluidMeshletBuildUniforms.hpp"
#include "gpu-meshlets/schema/CachedMeshletRingPlacement.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::render::gpuFluid {

// Plans 15 world-snapped concentric GPU fluid meshlet rings (0.5 m .. 524 km) with exact 2:1 nested alignment to
// eliminate cracks and swimming, returning the build uniform block and dirty ring bitmask.
[[nodiscard]] inline GpuFluidMeshletBuildUniforms planGpuFluidMeshletRings(
    glm::dvec2 observerChartMeters, double planetRadiusMeters, bool forceRebuildAll, std::uint32_t dirtyClipmapRingMask,
    std::array<gpuMeshlets::CachedMeshletRingPlacement, gpuFluidMeshletRingCount>& cachedRingsInOut) noexcept {
    GpuFluidMeshletBuildUniforms uniforms{};
    uniforms.planetRadiusAndReserved = {static_cast<float>(std::max(planetRadiusMeters, 1.0)), 0.0f, 0.0f, 0.0f};
    std::uint32_t dirtyMask = 0U;
    std::uint32_t firstDirtyMeshletIndex = gpuFluidMeshletTotalCount;
    std::uint32_t lastDirtyMeshletEnd = 0U;

    std::array<double, gpuFluidMeshletRingCount> originWestMeters{};
    std::array<double, gpuFluidMeshletRingCount> originNorthMeters{};
    std::array<double, gpuFluidMeshletRingCount> edgeMetersPerRing{};
    for (std::uint32_t ringIndex = 0U; ringIndex < gpuFluidMeshletRingCount; ++ringIndex) {
        const double edgeMeters = gpuFluidRingZeroMeshletEdgeMeters * static_cast<double>(1U << ringIndex);
        edgeMetersPerRing[ringIndex] = edgeMeters;
        const double halfSpanMeters = 0.5 * static_cast<double>(gpuFluidMeshletRingGridSide) * edgeMeters;
        const double snapStepMeters = (ringIndex + 1U < gpuFluidMeshletRingCount) ? (2.0 * edgeMeters) : edgeMeters;
        originWestMeters[ringIndex] =
            std::floor((observerChartMeters.x - halfSpanMeters) / snapStepMeters + 0.5) * snapStepMeters;
        originNorthMeters[ringIndex] =
            std::floor((observerChartMeters.y - halfSpanMeters) / snapStepMeters + 0.5) * snapStepMeters;
    }

    for (std::uint32_t ringIndex = 0U; ringIndex < gpuFluidMeshletRingCount; ++ringIndex) {
        const double edgeMeters = edgeMetersPerRing[ringIndex];
        std::uint32_t holeMinimumX = 0U;
        std::uint32_t holeMinimumZ = 0U;
        std::uint32_t holeMaximumX = 0U;
        std::uint32_t holeMaximumZ = 0U;
        if (ringIndex > 0U) {
            const std::int64_t rawMinimumX = static_cast<std::int64_t>(
                std::llround((originWestMeters[ringIndex - 1U] - originWestMeters[ringIndex]) / edgeMeters));
            const std::int64_t rawMinimumZ = static_cast<std::int64_t>(
                std::llround((originNorthMeters[ringIndex - 1U] - originNorthMeters[ringIndex]) / edgeMeters));
            const std::int64_t maximumHoleStart =
                static_cast<std::int64_t>(gpuFluidMeshletRingGridSide - gpuFluidMeshletInnerHoleSide);
            holeMinimumX = static_cast<std::uint32_t>(std::clamp<std::int64_t>(rawMinimumX, 0, maximumHoleStart));
            holeMinimumZ = static_cast<std::uint32_t>(std::clamp<std::int64_t>(rawMinimumZ, 0, maximumHoleStart));
            holeMaximumX = holeMinimumX + gpuFluidMeshletInnerHoleSide;
            holeMaximumZ = holeMinimumZ + gpuFluidMeshletInnerHoleSide;
        }

        const std::uint32_t firstMeshletIndex =
            ringIndex == 0U ? 0U : (gpuFluidMeshletRingZeroCount + (ringIndex - 1U) * gpuFluidMeshletOuterRingCount);
        auto& ringConfiguration = uniforms.rings[ringIndex];
        ringConfiguration.originChartEdgeAndFirstMeshlet = {
            static_cast<float>(originWestMeters[ringIndex]),
            static_cast<float>(originNorthMeters[ringIndex]),
            static_cast<float>(edgeMeters),
            static_cast<float>(firstMeshletIndex),
        };
        ringConfiguration.holeBoundsMeshlets = {holeMinimumX, holeMinimumZ, holeMaximumX, holeMaximumZ};

        // Map which unified 9-ring ColumnContextClipmap rings overlap this fluid ring's radial footprint.
        const double outerHalfExtentMeters = 0.5 * static_cast<double>(gpuFluidMeshletRingGridSide) * edgeMeters;
        const double innerHalfExtentMeters =
            ringIndex == 0U ? 0.0 : (0.5 * static_cast<double>(gpuFluidMeshletInnerHoleSide) * edgeMeters);
        std::uint32_t overlappingClipmapRings = 0U;
        for (std::uint32_t clipmapRing = 0U; clipmapRing < terrain::sparseSdf::sparseSdfClipmapRingCount;
             ++clipmapRing) {
            const double clipmapHalfExtent =
                0.5 * static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingSide) *
                static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[clipmapRing]);
            const double previousClipmapHalfExtent =
                clipmapRing == 0U ? 0.0
                                  : (0.5 * static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingSide) *
                                     static_cast<double>(
                                         terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[clipmapRing - 1U]));
            const bool overlaps = (clipmapRing + 1U == terrain::sparseSdf::sparseSdfClipmapRingCount ||
                                   clipmapHalfExtent >= innerHalfExtentMeters) &&
                                  (clipmapRing == 0U || previousClipmapHalfExtent <= outerHalfExtentMeters);
            if (overlaps) {
                overlappingClipmapRings |= (1U << clipmapRing);
            }
        }

        const auto& previous = cachedRingsInOut[ringIndex];
        const bool placementChanged = !previous.initialized ||
                                      previous.originWestMeters != originWestMeters[ringIndex] ||
                                      previous.originNorthMeters != originNorthMeters[ringIndex] ||
                                      previous.holeMinimumX != holeMinimumX || previous.holeMinimumZ != holeMinimumZ;
        if (forceRebuildAll || placementChanged || (dirtyClipmapRingMask & overlappingClipmapRings) != 0U) {
            const std::uint32_t ringMeshletCount =
                ringIndex == 0U ? gpuFluidMeshletRingZeroCount : gpuFluidMeshletOuterRingCount;
            dirtyMask |= (1U << ringIndex);
            firstDirtyMeshletIndex = std::min(firstDirtyMeshletIndex, firstMeshletIndex);
            lastDirtyMeshletEnd = std::max(lastDirtyMeshletEnd, firstMeshletIndex + ringMeshletCount);
            cachedRingsInOut[ringIndex] = {
                .originWestMeters = originWestMeters[ringIndex],
                .originNorthMeters = originNorthMeters[ringIndex],
                .holeMinimumX = holeMinimumX,
                .holeMinimumZ = holeMinimumZ,
                .holeMaximumX = holeMaximumX,
                .holeMaximumZ = holeMaximumZ,
                .initialized = true,
            };
        }
    }

    const std::uint32_t dispatchFirstMeshlet = (dirtyMask != 0U) ? firstDirtyMeshletIndex : 0U;
    const std::uint32_t dispatchMeshletCount = (dirtyMask != 0U && lastDirtyMeshletEnd > firstDirtyMeshletIndex)
                                                   ? (lastDirtyMeshletEnd - firstDirtyMeshletIndex)
                                                   : 0U;
    uniforms.dirtyRingMaskAndCounts = {dirtyMask, gpuFluidMeshletTotalCount, gpuFluidMeshletRingCount,
                                       dispatchFirstMeshlet};
    uniforms.planetRadiusAndReserved.y = std::bit_cast<float>(dispatchMeshletCount);
    return uniforms;
}

} // namespace derivean::render::gpuFluid
