#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

// Strictly corner-pure 4 m Mixed chunk continuous geomorph target: inside sea-ice zones (continuous planetary ice
// concentration > 1e-4), open-water corners sit 5 cm below waterline so 30-56 m geomorphing never plunges floe rims
// 64 m down, tilts floe normals horizontal, or tears adjacent floe/open-lead 4 m chunk edges apart.
[[nodiscard]] inline double resolveMixedChunkOpaqueCornerElevationMeters(
    double rawElevationMeters, const TranslucentWaterSample& waterSample) noexcept {
    if (!waterSample.hasWater) {
        return rawElevationMeters;
    }
    double opaqueElevationMeters = resolveOpaquePassElevationForTranslucentWater(rawElevationMeters, waterSample);
    if (waterSample.inSeaIceZone && waterSample.effectiveSeaIceBlend < floatingSeaIceOpaquePassThreshold) {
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

// Conservatively probes a neighboring chunk's full chart extent (near corners, far corners, and far midpoint across
// its neighbor width) against the planetary Delaunay sea-ice field so marginal-ice-zone crossings entering anywhere
// inside an adjacent 8-32 m chunk reliably trigger a watertight permanent Pass 1 closure skirt.
[[nodiscard]] inline bool neighborChunkMayContainFloatingSeaIce(
    glm::vec4 chunk, const SurfaceBorderSideDescriptor& descriptor, bool coarseNeighbor,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    std::uint32_t& hintTriangleIndex) noexcept {
    if (!planetary.hasAuthoritativeSeaIce || planetary.hydrosphere.cellSurfaceIceFraction.empty() ||
        planetary.hydrosphere.cellWaterDepthMeters.size() != planetary.hydrosphere.cellSurfaceIceFraction.size()) {
        return false;
    }
    const double chunkWidthMeters = static_cast<double>(chunk.z);
    const double neighborWidthMeters = coarseNeighbor ? (2.0 * chunkWidthMeters) : chunkWidthMeters;
    const auto resolveAxisOrigin = [&](double ownOriginMeters, int outwardComponent) noexcept -> double {
        if (outwardComponent < 0) {
            return ownOriginMeters - neighborWidthMeters;
        }
        if (outwardComponent > 0) {
            return ownOriginMeters + chunkWidthMeters;
        }
        return coarseNeighbor ? (std::floor(ownOriginMeters / neighborWidthMeters) * neighborWidthMeters)
                              : ownOriginMeters;
    };
    const double neighborMinimumEastMeters =
        resolveAxisOrigin(static_cast<double>(chunk.x), descriptor.outwardDirection.x);
    const double neighborMinimumSouthMeters =
        resolveAxisOrigin(static_cast<double>(chunk.y), descriptor.outwardDirection.y);
    const double neighborMaximumEastMeters = neighborMinimumEastMeters + neighborWidthMeters;
    const double neighborMaximumSouthMeters = neighborMinimumSouthMeters + neighborWidthMeters;
    const double neighborMidpointEastMeters = neighborMinimumEastMeters + 0.5 * neighborWidthMeters;
    const double neighborMidpointSouthMeters = neighborMinimumSouthMeters + 0.5 * neighborWidthMeters;
    const std::array<glm::dvec2, 8U> probeChartPoints{{
        {neighborMinimumEastMeters, neighborMinimumSouthMeters},
        {neighborMidpointEastMeters, neighborMinimumSouthMeters},
        {neighborMaximumEastMeters, neighborMinimumSouthMeters},
        {neighborMinimumEastMeters, neighborMidpointSouthMeters},
        {neighborMaximumEastMeters, neighborMidpointSouthMeters},
        {neighborMinimumEastMeters, neighborMaximumSouthMeters},
        {neighborMidpointEastMeters, neighborMaximumSouthMeters},
        {neighborMaximumEastMeters, neighborMaximumSouthMeters},
    }};
    const std::size_t cellCount = planetary.hydrosphere.cellSurfaceIceFraction.size();
    for (const glm::dvec2 probePoint : probeChartPoints) {
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, probePoint, radiusMeters);
        const auto located = engine::surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(planetary, direction,
                                                                                              hintTriangleIndex, true);
        for (const std::uint32_t cellIndex : located.vertexCellIndices) {
            if (cellIndex < cellCount && planetary.hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f &&
                planetary.hydrosphere.cellSurfaceIceFraction[cellIndex] > 1.0e-4f) {
                return true;
            }
        }
    }
    return false;
}

inline void detectNeighborChunkSeaIceBorders(glm::vec4 chunk,
                                             const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                             const engine::surfaceExplorer::SurfaceExplorer* explorer,
                                             double radiusMeters, std::uint32_t& hintTriangleIndex,
                                             std::array<bool, 4U>& sideBordersCombinedSeaIceInOut) noexcept {
    if (planetary == nullptr || explorer == nullptr || !planetary->hasAuthoritativeSeaIce) {
        return;
    }
    const unsigned coarseEdges = static_cast<unsigned>(chunk.w);
    for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
        if (sideBordersCombinedSeaIceInOut[sideIndex]) {
            continue;
        }
        const auto& descriptor = surfaceBorderSideDescriptors[sideIndex];
        const bool coarseNeighbor = (coarseEdges & descriptor.sideBit) != 0U;
        if (neighborChunkMayContainFloatingSeaIce(chunk, descriptor, coarseNeighbor, *planetary, *explorer,
                                                  radiusMeters, hintTriangleIndex)) {
            sideBordersCombinedSeaIceInOut[sideIndex] = true;
        }
    }
}

// Emits permanent watertight Pass 1 seabed-to-waterline closure skirts (morph = 0, upward shading normal) along
// separated 8-32 m heightfield edges that border either a coarse 64 m combined-pass chunk or an adjacent
// combined-pass sea-ice heightfield chunk.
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
        const bool coarseNeighbor = (coarseEdges & descriptor.sideBit) != 0U;
        const bool bordersCoarseCombinedWater = chunk.z >= maximumTranslucentWaterChunkMeters && coarseNeighbor;
        if (!bordersCoarseCombinedWater && !sideBordersCombinedSeaIce[sideIndex]) {
            continue;
        }
        const int stepSlots = coarseNeighbor ? 2 : 1;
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
            const float firstTop = std::max(firstSeabed, firstWater - 0.01f);
            const float secondTop = std::max(secondSeabed, secondWater - 0.01f);
            if (firstTop - firstSeabed <= 0.01f && secondTop - secondSeabed <= 0.01f) {
                continue;
            }
            const std::size_t firstVertex = readVertexIndex(firstCorner);
            const std::size_t secondVertex = readVertexIndex(secondCorner);
            const float blendedPackedTemperature = blendPackedSurfaceTemperatureAndAttributes(
                seabedTemperatures[firstVertex], seabedTemperatures[secondVertex], 0.5f);
            // Permanent closure skirt: bypasses 56 m wall geomorph collapse and uses upward seabed shading normal.
            appendSlopedSurfaceWallPacked(wallWords, chunk, secondCorner, firstCorner, secondSeabed, firstSeabed,
                                          secondTop, firstTop, blendedPackedTemperature, seabedAlbedos[firstVertex],
                                          false, nullptr, true);
        }
    }
}

} // namespace derivean::render::world
