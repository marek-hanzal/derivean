// CPU clipmap mirror evaluator and full-mesh GPU adaptive quadtree readback helpers for steep-relief flight
// stability regression checks.
#pragma once

#include "AdaptiveTerrainReadbackSnapshot.hpp"
#include "AdaptiveTerrainTriangleCollisionParityCheck.hpp"
#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/fn/QuantizeGpuTerrainMeshletVertex.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline double sampleCpuClipmapRingElevationMeters(
    const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, double chartEastMeters, double chartSouthMeters,
    std::uint32_t ringIndex) noexcept {
    const std::uint32_t ringSide = std::max(gridUniforms.clipmapDimensionsAndCounts.x, 2U);
    const std::uint32_t ringCount =
        std::clamp(gridUniforms.clipmapDimensionsAndCounts.y, 1U, terrain::sparseSdf::sparseSdfClipmapRingCount);
    const std::uint32_t clampedRing = std::min(ringIndex, ringCount - 1U);
    const std::uint32_t wrapMask = ringSide - 1U;
    const glm::vec4 ringDescriptor = gridUniforms.clipmapRingOriginsAndSpacing[clampedRing];
    const double cellSpacingMeters = std::max(static_cast<double>(ringDescriptor.z), 0.05);
    const double localEast = (chartEastMeters - static_cast<double>(ringDescriptor.x)) / cellSpacingMeters;
    const double localSouth = (chartSouthMeters - static_cast<double>(ringDescriptor.y)) / cellSpacingMeters;
    const double clampedEast = std::clamp(localEast, 0.0, static_cast<double>(ringSide) - 1.001);
    const double clampedSouth = std::clamp(localSouth, 0.0, static_cast<double>(ringSide) - 1.001);
    const std::uint32_t packedWrapOrigin = std::bit_cast<std::uint32_t>(ringDescriptor.w);
    const std::uint32_t wrapOriginEast = packedWrapOrigin & 0xFFFFU;
    const std::uint32_t wrapOriginSouth = (packedWrapOrigin >> 16U) & 0xFFFFU;
    const auto baseEastCell = static_cast<std::uint32_t>(std::floor(clampedEast));
    const auto baseSouthCell = static_cast<std::uint32_t>(std::floor(clampedSouth));
    const double fractionEast = std::clamp(clampedEast - static_cast<double>(baseEastCell), 0.0, 1.0);
    const double fractionSouth = std::clamp(clampedSouth - static_cast<double>(baseSouthCell), 0.0, 1.0);
    const std::uint32_t wrappedEast0 = (baseEastCell + wrapOriginEast) & wrapMask;
    const std::uint32_t wrappedSouth0 = (baseSouthCell + wrapOriginSouth) & wrapMask;
    const std::uint32_t wrappedEast1 = (wrappedEast0 + 1U) & wrapMask;
    const std::uint32_t wrappedSouth1 = (wrappedSouth0 + 1U) & wrapMask;
    const std::uint32_t ringBaseOffset = clampedRing * ringSide * ringSide;
    const auto lookupCell = [&](std::uint32_t eastIndex,
                                std::uint32_t southIndex) noexcept -> const terrain::sparseSdf::GpuColumnContextCell* {
        const std::size_t cellIndex = static_cast<std::size_t>(ringBaseOffset + southIndex * ringSide + eastIndex);
        return cellIndex < clipmapState.cpuCells.size() ? &clipmapState.cpuCells[cellIndex] : nullptr;
    };
    const auto* cell00 = lookupCell(wrappedEast0, wrappedSouth0);
    const auto* cell10 = lookupCell(wrappedEast1, wrappedSouth0);
    const auto* cell01 = lookupCell(wrappedEast0, wrappedSouth1);
    const auto* cell11 = lookupCell(wrappedEast1, wrappedSouth1);
    if (cell00 == nullptr || cell10 == nullptr || cell01 == nullptr || cell11 == nullptr) {
        return 0.0;
    }
    const double elevation00 = static_cast<double>(cell00->elevationAndWater.x);
    const double elevation10 = static_cast<double>(cell10->elevationAndWater.x);
    const double elevation01 = static_cast<double>(cell01->elevationAndWater.x);
    const double elevation11 = static_cast<double>(cell11->elevationAndWater.x);
    if (terrain::sparseSdf::clipmapRingUsesSubcellElevation(clampedRing)) {
        const std::uint16_t residualEast00Bits =
            static_cast<std::uint16_t>(cell00->packedSubcellResidualsEastSouth & 0xFFFFU);
        const std::uint16_t residualSouth00Bits =
            static_cast<std::uint16_t>(cell00->packedSubcellResidualsEastSouth >> 16U);
        const std::uint16_t residualCenter00Bits =
            static_cast<std::uint16_t>(cell00->packedSubcellResidualCenterAndReserved & 0xFFFFU);
        const std::uint16_t residualSouth10Bits =
            static_cast<std::uint16_t>(cell10->packedSubcellResidualsEastSouth >> 16U);
        const std::uint16_t residualEast01Bits =
            static_cast<std::uint16_t>(cell01->packedSubcellResidualsEastSouth & 0xFFFFU);
        if ((residualEast00Bits | residualSouth00Bits | residualCenter00Bits | residualSouth10Bits |
             residualEast01Bits) != 0U) {
            const auto decodeResidual = [](std::uint16_t residualBits) noexcept -> double {
                return static_cast<double>(engine::branchlessMath::decodeBinary16ToFloatBranchless(residualBits));
            };
            const double northMidpoint = 0.5 * (elevation00 + elevation10) + decodeResidual(residualEast00Bits);
            const double southMidpoint = 0.5 * (elevation01 + elevation11) + decodeResidual(residualEast01Bits);
            const double westMidpoint = 0.5 * (elevation00 + elevation01) + decodeResidual(residualSouth00Bits);
            const double eastMidpoint = 0.5 * (elevation10 + elevation11) + decodeResidual(residualSouth10Bits);
            const double centerMidpoint =
                0.25 * (elevation00 + elevation10 + elevation01 + elevation11) + decodeResidual(residualCenter00Bits);
            const bool eastHalf = fractionEast >= 0.5;
            const bool southHalf = fractionSouth >= 0.5;
            const double subFractionEast = eastHalf ? ((fractionEast - 0.5) * 2.0) : (fractionEast * 2.0);
            const double subFractionSouth = southHalf ? ((fractionSouth - 0.5) * 2.0) : (fractionSouth * 2.0);
            const double quadrant00 =
                !eastHalf ? (!southHalf ? elevation00 : westMidpoint) : (!southHalf ? northMidpoint : centerMidpoint);
            const double quadrant10 =
                !eastHalf ? (!southHalf ? northMidpoint : centerMidpoint) : (!southHalf ? elevation10 : eastMidpoint);
            const double quadrant01 =
                !eastHalf ? (!southHalf ? westMidpoint : elevation01) : (!southHalf ? centerMidpoint : southMidpoint);
            const double quadrant11 =
                !eastHalf ? (!southHalf ? centerMidpoint : southMidpoint) : (!southHalf ? eastMidpoint : elevation11);
            const double topEdge = quadrant00 + (quadrant10 - quadrant00) * subFractionEast;
            const double bottomEdge = quadrant01 + (quadrant11 - quadrant01) * subFractionEast;
            return topEdge + (bottomEdge - topEdge) * subFractionSouth;
        }
    }
    const double topEdge = elevation00 + (elevation10 - elevation00) * fractionEast;
    const double bottomEdge = elevation01 + (elevation11 - elevation01) * fractionEast;
    return topEdge + (bottomEdge - topEdge) * fractionSouth;
}

[[nodiscard]] inline double sampleCpuClipmapBlendedElevationMeters(
    const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, double chartEastMeters, double chartSouthMeters,
    std::uint32_t& selectedRingOut) noexcept {
    const std::uint32_t ringSide = std::max(gridUniforms.clipmapDimensionsAndCounts.x, 2U);
    const std::uint32_t ringCount =
        std::clamp(gridUniforms.clipmapDimensionsAndCounts.y, 1U, terrain::sparseSdf::sparseSdfClipmapRingCount);
    const std::uint32_t minimumValidRing = (gridUniforms.clipmapDimensionsAndCounts.w >> 8U) & 0xFU;
    const std::uint32_t startRing = std::min(minimumValidRing, ringCount - 1U);
    for (std::uint32_t ringIndex = startRing; ringIndex < ringCount; ++ringIndex) {
        const glm::vec4 ringDescriptor = gridUniforms.clipmapRingOriginsAndSpacing[ringIndex];
        const double cellSpacingMeters = std::max(static_cast<double>(ringDescriptor.z), 0.05);
        const double localEast = (chartEastMeters - static_cast<double>(ringDescriptor.x)) / cellSpacingMeters;
        const double localSouth = (chartSouthMeters - static_cast<double>(ringDescriptor.y)) / cellSpacingMeters;
        const bool isLastRing = (ringIndex + 1U == ringCount);
        const double edgeDistanceCells =
            std::min(std::min(localEast, localSouth), std::min(static_cast<double>(ringSide) - 1.0 - localEast,
                                                               static_cast<double>(ringSide) - 1.0 - localSouth));
        if (!isLastRing && edgeDistanceCells < 1.5) {
            continue;
        }
        selectedRingOut = ringIndex;
        const double fineElevation = sampleCpuClipmapRingElevationMeters(clipmapState, gridUniforms, chartEastMeters,
                                                                         chartSouthMeters, ringIndex);
        if (!isLastRing) {
            const double normalizedBorder = std::clamp((edgeDistanceCells - 1.5) / 8.0, 0.0, 1.0);
            const double coarseBlendWeight = 1.0 - normalizedBorder * normalizedBorder * (3.0 - 2.0 * normalizedBorder);
            if (coarseBlendWeight > 1.0e-4) {
                const double coarseElevation = sampleCpuClipmapRingElevationMeters(
                    clipmapState, gridUniforms, chartEastMeters, chartSouthMeters, ringIndex + 1U);
                return fineElevation + (coarseElevation - fineElevation) * coarseBlendWeight;
            }
        }
        return fineElevation;
    }
    selectedRingOut = ringCount - 1U;
    return sampleCpuClipmapRingElevationMeters(clipmapState, gridUniforms, chartEastMeters, chartSouthMeters,
                                               selectedRingOut);
}

struct DownloadedAdaptiveMeshCache {
    AdaptiveTerrainReadbackSnapshot snapshot{};
    std::vector<render::gpuMeshlets::GpuTerrainMeshletVertex> allVertices{};
    std::vector<render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds> allBounds{};
    std::array<std::uint16_t, render::gpuMeshlets::gpuTerrainMeshletTotalIndexCount> indexTable{};
    bool valid = false;

    [[nodiscard]] bool samplePoint(double eastMeters, double southMeters, double& elevationOut,
                                   double& morphFactorOut) const noexcept {
        if (!valid) {
            return false;
        }
        constexpr std::uint32_t surfaceVerticesPerPatch = render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount;
        constexpr std::uint32_t surfaceIndexCount = render::gpuMeshlets::gpuTerrainMeshletSurfaceTriangleCount * 3U;
        for (std::uint32_t leafIndex = 0U; leafIndex < snapshot.activeLeafCount; ++leafIndex) {
            const glm::vec4 node = snapshot.leafPatchNodes[leafIndex];
            const double nodeWest = static_cast<double>(node.x);
            const double nodeNorth = static_cast<double>(node.y);
            const double nodeEdge = static_cast<double>(node.z);
            if (eastMeters < nodeWest - 1.0e-3 || eastMeters > nodeWest + nodeEdge + 1.0e-3 ||
                southMeters < nodeNorth - 1.0e-3 || southMeters > nodeNorth + nodeEdge + 1.0e-3) {
                continue;
            }
            const auto* patchVertices =
                allVertices.data() + static_cast<std::size_t>(leafIndex) * surfaceVerticesPerPatch;
            const auto& bounds = allBounds[leafIndex];
            for (std::uint32_t indexOffset = 0U; indexOffset < surfaceIndexCount; indexOffset += 3U) {
                const glm::vec3 position0 = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                    patchVertices[indexTable[indexOffset + 0U]], bounds, false);
                const glm::vec3 position1 = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                    patchVertices[indexTable[indexOffset + 1U]], bounds, false);
                const glm::vec3 position2 = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                    patchVertices[indexTable[indexOffset + 2U]], bounds, false);
                double candidateElevation = 0.0;
                if (interpolateAdaptiveTriangleElevationMeters(position0, position1, position2, eastMeters, southMeters,
                                                               candidateElevation)) {
                    elevationOut = candidateElevation;
                    const double packedLevelAndMorph = std::max(static_cast<double>(node.w), 0.0);
                    morphFactorOut =
                        std::clamp((packedLevelAndMorph - std::floor(packedLevelAndMorph)) * (256.0 / 255.0), 0.0, 1.0);
                    return true;
                }
            }
        }
        return false;
    }
};

[[nodiscard]] inline DownloadedAdaptiveMeshCache downloadAllAdaptiveMeshLeaves(
    render::device::GraphicsDevice& graphicsDevice, const render::adaptiveTerrain::AdaptiveTerrainRenderer& adaptive) {
    DownloadedAdaptiveMeshCache cache{};
    cache.snapshot = downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, adaptive);
    SDL_GPUBuffer* verticesBuffer = adaptive.activePatchVerticesBuffer();
    SDL_GPUBuffer* boundsBuffer = adaptive.activePatchQuantizationBoundsBuffer();
    if (!cache.snapshot.valid || verticesBuffer == nullptr || boundsBuffer == nullptr) {
        return cache;
    }
    constexpr std::uint32_t surfaceVerticesPerPatch = render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount;
    const std::uint32_t verticesBytes =
        cache.snapshot.activeLeafCount * surfaceVerticesPerPatch *
        static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex));
    const std::uint32_t boundsBytes =
        cache.snapshot.activeLeafCount *
        static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds));
    cache.allVertices.resize(static_cast<std::size_t>(cache.snapshot.activeLeafCount) * surfaceVerticesPerPatch);
    cache.allBounds.resize(cache.snapshot.activeLeafCount);
    if (!downloadAdaptiveTerrainBufferRange(graphicsDevice.deviceHandle(), verticesBuffer, 0U, verticesBytes,
                                            cache.allVertices.data()) ||
        !downloadAdaptiveTerrainBufferRange(graphicsDevice.deviceHandle(), boundsBuffer, 0U, boundsBytes,
                                            cache.allBounds.data())) {
        return cache;
    }
    cache.indexTable = render::gpuMeshlets::buildStaticMeshletIndexTable();
    cache.valid = true;
    return cache;
}

} // namespace derivean::application::test
