#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

// Continuous 8-32 m heightfield chunks cannot emit 3D floating sea-ice keel gaps, so chunks carrying floating sea
// ice stay on the combined Pass 1 water+ice path (preventing -64 m snow-to-abyss curtains and tilted floe normals).
[[nodiscard]] inline bool isFloatingSeaIceHeightfieldSample(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& ocean) noexcept {
    return ocean.hasWater && (ocean.seaIceConcentrationFraction > 1.0e-4f || ocean.seaIceBlendWeight > 1.0e-4f);
}

// Resolves a 4 m Mixed chunk continuous geomorph corner elevation: on chunks containing floating sea-ice floes,
// open-water corners stay 5 cm below the waterline so 30-56 m geomorphing never plunges floe rims 64 m down or tilts
// floe top normals horizontal while still keeping Pass 1 strictly behind Pass 2 water.
[[nodiscard]] inline double resolveMixedChunkOpaqueCornerElevationMeters(double rawElevationMeters,
                                                                         const TranslucentWaterSample& waterSample,
                                                                         bool chunkHasFloatingSeaIce) noexcept {
    if (!waterSample.hasWater) {
        return rawElevationMeters;
    }
    double opaqueElevationMeters = resolveOpaquePassElevationForTranslucentWater(rawElevationMeters, waterSample);
    if (chunkHasFloatingSeaIce && waterSample.effectiveSeaIceBlend < floatingSeaIceOpaquePassThreshold) {
        opaqueElevationMeters = std::max(opaqueElevationMeters, waterSample.liquidWaterElevationMeters - 0.05);
    }
    return opaqueElevationMeters;
}

inline void recordGhostBorderSeaIceNeighbor(std::size_t paddedRow, std::size_t paddedColumn,
                                            std::array<bool, 4U>& sideBordersCombinedSeaIceOut) noexcept {
    constexpr std::size_t lastPaddedIndex = heightfieldPaddedVerticesPerSide - 1U;
    if (paddedColumn == 0U && paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide) {
        sideBordersCombinedSeaIceOut[0U] = true; // West neighbor
    }
    if (paddedColumn == lastPaddedIndex && paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide) {
        sideBordersCombinedSeaIceOut[1U] = true; // East neighbor
    }
    if (paddedRow == 0U && paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide) {
        sideBordersCombinedSeaIceOut[2U] = true; // North neighbor
    }
    if (paddedRow == lastPaddedIndex && paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide) {
        sideBordersCombinedSeaIceOut[3U] = true; // South neighbor
    }
}

[[nodiscard]] inline bool scanHeightfieldTemplatesForFloatingSeaIce(
    std::span<const DynamicFlowCellTemplate> paddedTemplates,
    std::array<bool, 4U>& sideBordersCombinedSeaIceOut) noexcept {
    sideBordersCombinedSeaIceOut = {};
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const bool interiorRow = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const bool interiorColumn = paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide;
            if (!interiorRow && !interiorColumn) {
                continue;
            }
            const auto& ocean =
                paddedTemplates[paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn].oceanSurfaceDecomposition;
            if (isFloatingSeaIceHeightfieldSample(ocean)) {
                if (interiorRow && interiorColumn) {
                    return true;
                }
                recordGhostBorderSeaIceNeighbor(paddedRow, paddedColumn, sideBordersCombinedSeaIceOut);
            }
        }
    }
    return false;
}

// Emits watertight Pass 1 seabed-to-waterline closure skirts along separated 8-32 m heightfield edges that border
// either a coarse 64 m combined-pass chunk or an adjacent combined-pass sea-ice heightfield chunk, preventing grazing
// eye rays from escaping beneath the neighboring single-pass water sheet into the skybox or distant islands.
inline void appendWaterHeightfieldClosureSkirts(
    std::vector<glm::vec4>& wallWords, glm::vec4 chunk,
    const std::array<float, heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide + 3U>& seabedElevations,
    const std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U>& seabedTemperatures,
    const std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U>& seabedAlbedos,
    const TranslucentWaterChunkGrid& waterGrid, const std::array<bool, 4U>& sideBordersCombinedSeaIce) {
    if (!waterGrid.anyInteriorWater) {
        return;
    }
    const unsigned coarseEdges = static_cast<unsigned>(chunk.w);
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const auto readPaddedIndex = [](glm::ivec2 corner) noexcept -> std::size_t {
        return static_cast<std::size_t>(corner.y + 1) * heightfieldPaddedVerticesPerSide +
               static_cast<std::size_t>(corner.x + 1);
    };
    const auto readVertexIndex = [](glm::ivec2 corner) noexcept -> std::size_t {
        return static_cast<std::size_t>(corner.y) * heightfieldVerticesPerSide + static_cast<std::size_t>(corner.x);
    };

    for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
        const auto& descriptor = surfaceBorderSideDescriptors[sideIndex];
        const bool bordersCoarseCombinedWater =
            chunk.z >= maximumTranslucentWaterChunkMeters && (coarseEdges & descriptor.sideBit) != 0U;
        if (!bordersCoarseCombinedWater && !sideBordersCombinedSeaIce[sideIndex]) {
            continue;
        }
        const int stepSlots = bordersCoarseCombinedWater ? 2 : 1;
        for (int offset = 0; offset < cellsPerSide; offset += stepSlots) {
            const glm::ivec2 firstCorner = descriptor.startVertex + offset * descriptor.tangentDirection;
            const glm::ivec2 secondCorner = firstCorner + stepSlots * descriptor.tangentDirection;
            const std::size_t firstPadded = readPaddedIndex(firstCorner);
            const std::size_t secondPadded = readPaddedIndex(secondCorner);
            if (waterGrid.cornerHasWater[firstPadded] == 0U && waterGrid.cornerHasWater[secondPadded] == 0U) {
                continue;
            }
            const float firstSeabed = seabedElevations[firstPadded];
            const float secondSeabed = seabedElevations[secondPadded];
            const float firstWater = waterGrid.cornerHasKnownWaterElevation[firstPadded] != 0U
                                         ? waterGrid.waterSurfaceElevationsMeters[firstPadded]
                                         : firstSeabed;
            const float secondWater = waterGrid.cornerHasKnownWaterElevation[secondPadded] != 0U
                                          ? waterGrid.waterSurfaceElevationsMeters[secondPadded]
                                          : secondSeabed;
            const float firstTop = std::max(firstSeabed, firstWater);
            const float secondTop = std::max(secondSeabed, secondWater);
            if (firstTop - firstSeabed <= 0.01f && secondTop - secondSeabed <= 0.01f) {
                continue;
            }
            const std::size_t firstVertex = readVertexIndex(firstCorner);
            const std::size_t secondVertex = readVertexIndex(secondCorner);
            const float averageTemperature =
                0.5f * (seabedTemperatures[firstVertex] + seabedTemperatures[secondVertex]);
            // Reverse endpoint winding faces inward into the separated chunk toward the underwater camera ray.
            appendSlopedSurfaceWallPacked(wallWords, chunk, secondCorner, firstCorner, secondSeabed, firstSeabed,
                                          secondTop, firstTop, averageTemperature, seabedAlbedos[firstVertex], false,
                                          nullptr);
        }
    }
}

} // namespace derivean::render::world
