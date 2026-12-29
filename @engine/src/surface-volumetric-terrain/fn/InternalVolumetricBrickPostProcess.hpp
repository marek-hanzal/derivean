#pragma once

#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBoundaryTargets.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Welds crease-split perimeter vertices by canonical 1e-4 m quantization, projects coarse-neighbor boundary vertices
// (strictly on key.coarseEdgesMask faces) by one shared averaged normal displacement so >= 48-degree creases never
// tear open, extrudes vertical downward skirts along all open horizontal perimeter edges of every Band A brick so
// stepped magma slabs and steep 3D cliffs never open 1px black slits, and refreshes post-skirt vertical bounds.
inline void projectAndSealCoarseNeighborBoundaries(const VolumetricTerrainBrickKey& key,
                                                   const dualContouring::HermiteSampledGrid& sampledGrid,
                                                   const VolumetricTerrainColumnGrid& columnGrid,
                                                   VolumetricTerrainBrickMesh& brickMesh) {
    if (brickMesh.vertices.empty() || brickMesh.triangleIndices.size() < 3U) {
        return;
    }
    const double spacingMeters = sampledGrid.specification.cellSpacingMeters;
    const double minimumEastMeters = static_cast<double>(key.originEastMeters);
    const double maximumEastMeters = minimumEastMeters + static_cast<double>(key.brickEdgeMeters);
    const double minimumSouthMeters = static_cast<double>(key.originSouthMeters);
    const double maximumSouthMeters = minimumSouthMeters + static_cast<double>(key.brickEdgeMeters);
    const double perimeterBandMeters = 0.52 * spacingMeters;
    const auto computePerimeterFaceMask = [&](const glm::dvec3& positionChart) noexcept -> std::uint8_t {
        std::uint8_t faceMask = 0U;
        if (positionChart.x - minimumEastMeters <= perimeterBandMeters) {
            faceMask |= surfaceExplorer::westCoarseEdge;
        }
        if (maximumEastMeters - positionChart.x <= perimeterBandMeters) {
            faceMask |= surfaceExplorer::eastCoarseEdge;
        }
        if (positionChart.z - minimumSouthMeters <= perimeterBandMeters) {
            faceMask |= surfaceExplorer::northCoarseEdge;
        }
        if (maximumSouthMeters - positionChart.z <= perimeterBandMeters) {
            faceMask |= surfaceExplorer::southCoarseEdge;
        }
        return faceMask;
    };

    constexpr std::uint32_t invalidVertexIndex = std::numeric_limits<std::uint32_t>::max();
    constexpr double quantizationScalePerMeter = 10'000.0;
    const auto quantizeCoordinate = [](float value) noexcept -> std::int64_t {
        return static_cast<std::int64_t>(std::llround(static_cast<double>(value) * quantizationScalePerMeter));
    };

    const std::size_t originalVertexCount = brickMesh.vertices.size();
    thread_local std::vector<std::uint8_t> sourcePerimeterMasks;
    thread_local std::vector<std::uint32_t> sourceToWeldedIdentifier;
    thread_local std::vector<PerimeterVertexSortEntry> perimeterSortEntries;
    sourcePerimeterMasks.assign(originalVertexCount, 0U);
    sourceToWeldedIdentifier.assign(originalVertexCount, invalidVertexIndex);
    perimeterSortEntries.clear();

    for (std::size_t vertexIndex = 0U; vertexIndex < originalVertexCount; ++vertexIndex) {
        const glm::vec3 position = brickMesh.vertices[vertexIndex].positionChartMeters;
        const std::uint8_t faceMask = computePerimeterFaceMask(glm::dvec3(position));
        if (faceMask == 0U) {
            continue;
        }
        sourcePerimeterMasks[vertexIndex] = faceMask;
        perimeterSortEntries.push_back(
            {{quantizeCoordinate(position.x), quantizeCoordinate(position.y), quantizeCoordinate(position.z)},
             static_cast<std::uint32_t>(vertexIndex)});
    }
    if (perimeterSortEntries.empty()) {
        return;
    }

    std::ranges::sort(perimeterSortEntries);
    thread_local std::vector<glm::dvec3> weldedPositions;
    thread_local std::vector<glm::dvec3> weldedUnitNormals;
    thread_local std::vector<std::uint8_t> weldedPerimeterMasks;
    weldedPositions.clear();
    weldedUnitNormals.clear();
    weldedPerimeterMasks.clear();

    for (std::size_t runStart = 0U; runStart < perimeterSortEntries.size();) {
        std::size_t runEnd = runStart + 1U;
        while (runEnd < perimeterSortEntries.size() &&
               perimeterSortEntries[runEnd].quantizedKey == perimeterSortEntries[runStart].quantizedKey) {
            ++runEnd;
        }
        const std::uint32_t representativeSource = perimeterSortEntries[runStart].sourceVertexIndex;
        const auto weldedIdentifier = static_cast<std::uint32_t>(weldedPositions.size());
        glm::dvec3 normalSum{0.0, 0.0, 0.0};
        std::uint8_t combinedMask = 0U;
        for (std::size_t entryIndex = runStart; entryIndex < runEnd; ++entryIndex) {
            const std::uint32_t sourceIndex = perimeterSortEntries[entryIndex].sourceVertexIndex;
            sourceToWeldedIdentifier[sourceIndex] = weldedIdentifier;
            normalSum += glm::dvec3(brickMesh.vertices[sourceIndex].unitNormal);
            combinedMask |= sourcePerimeterMasks[sourceIndex];
        }
        const double normalLength = glm::length(normalSum);
        weldedPositions.emplace_back(brickMesh.vertices[representativeSource].positionChartMeters);
        weldedUnitNormals.push_back(normalLength > 1.0e-8
                                        ? (normalSum / normalLength)
                                        : glm::dvec3(brickMesh.vertices[representativeSource].unitNormal));
        weldedPerimeterMasks.push_back(combinedMask);
        runStart = runEnd;
    }

    thread_local std::vector<PerimeterDirectedEdgeEntry> perimeterDirectedEdges;
    perimeterDirectedEdges.clear();
    const std::size_t surfaceIndexCount = brickMesh.triangleIndices.size();
    for (std::size_t offset = 0U; offset + 2U < surfaceIndexCount; offset += 3U) {
        const std::array<std::uint32_t, 3U> sourceCorners{brickMesh.triangleIndices[offset],
                                                          brickMesh.triangleIndices[offset + 1U],
                                                          brickMesh.triangleIndices[offset + 2U]};
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const std::uint32_t firstSource = sourceCorners[slot];
            const std::uint32_t secondSource = sourceCorners[(slot + 1U) % 3U];
            const std::uint32_t firstWelded = sourceToWeldedIdentifier[firstSource];
            const std::uint32_t secondWelded = sourceToWeldedIdentifier[secondSource];
            if (firstWelded != invalidVertexIndex && secondWelded != invalidVertexIndex &&
                firstWelded != secondWelded) {
                perimeterDirectedEdges.push_back({std::min(firstWelded, secondWelded),
                                                  std::max(firstWelded, secondWelded), firstWelded, secondWelded,
                                                  firstSource, secondSource});
            }
        }
    }
    std::ranges::sort(perimeterDirectedEdges);

    thread_local std::vector<std::uint8_t> weldedIsOpenBoundary;
    thread_local std::vector<PerimeterDirectedEdgeEntry> openBoundaryEdges;
    weldedIsOpenBoundary.assign(weldedPositions.size(), 0U);
    openBoundaryEdges.clear();
    for (std::size_t runStart = 0U; runStart < perimeterDirectedEdges.size();) {
        std::size_t runEnd = runStart + 1U;
        while (runEnd < perimeterDirectedEdges.size() &&
               perimeterDirectedEdges[runEnd].minimumWeldedIdentifier ==
                   perimeterDirectedEdges[runStart].minimumWeldedIdentifier &&
               perimeterDirectedEdges[runEnd].maximumWeldedIdentifier ==
                   perimeterDirectedEdges[runStart].maximumWeldedIdentifier) {
            ++runEnd;
        }
        if ((runEnd - runStart) == 1U) {
            const PerimeterDirectedEdgeEntry& edge = perimeterDirectedEdges[runStart];
            weldedIsOpenBoundary[edge.firstWeldedIdentifier] = 1U;
            weldedIsOpenBoundary[edge.secondWeldedIdentifier] = 1U;
            openBoundaryEdges.push_back(edge);
        }
        runStart = runEnd;
    }

    if (key.coarseEdgesMask != 0U) {
        thread_local std::vector<glm::vec3> weldedProjectionDisplacements;
        weldedProjectionDisplacements.assign(weldedPositions.size(), glm::vec3{0.0f, 0.0f, 0.0f});
        for (std::size_t weldedIndex = 0U; weldedIndex < weldedPositions.size(); ++weldedIndex) {
            if (weldedIsOpenBoundary[weldedIndex] == 0U) {
                continue;
            }
            const auto coarseMask = static_cast<std::uint8_t>(weldedPerimeterMasks[weldedIndex] & key.coarseEdgesMask);
            if (coarseMask != 0U) {
                weldedProjectionDisplacements[weldedIndex] = computeCoarseBoundaryProjectionDisplacement(
                    key.brickEdgeMeters, sampledGrid, columnGrid, weldedPositions[weldedIndex],
                    weldedUnitNormals[weldedIndex], coarseMask, minimumEastMeters, maximumEastMeters,
                    minimumSouthMeters, maximumSouthMeters);
            }
        }
        for (const PerimeterVertexSortEntry& entry : perimeterSortEntries) {
            brickMesh.vertices[entry.sourceVertexIndex].positionChartMeters +=
                weldedProjectionDisplacements[sourceToWeldedIdentifier[entry.sourceVertexIndex]];
        }
    }

    // Extrude vertical downward skirts along all open horizontal perimeter edges so stepped magma slabs (1.7 m) and
    // steep 3D alpine cliffs never open 1px black slits across same-size or 2:1 Band A brick boundaries.
    const float skirtDropMeters = static_cast<float>(std::clamp(std::max(1.5 * spacingMeters, 2.4), 0.35, 32.0));
    thread_local std::vector<std::uint32_t> sourceToSkirtBottomIndex;
    sourceToSkirtBottomIndex.assign(originalVertexCount, invalidVertexIndex);
    const auto acquireVerticalSkirtBottomVertex = [&](std::uint32_t sourceVertexIndex) -> std::uint32_t {
        if (sourceToSkirtBottomIndex[sourceVertexIndex] != invalidVertexIndex) {
            return sourceToSkirtBottomIndex[sourceVertexIndex];
        }
        VolumetricTerrainVertex dropVertex = brickMesh.vertices[sourceVertexIndex];
        dropVertex.positionChartMeters.y -= skirtDropMeters;
        const auto bottomIndex = static_cast<std::uint32_t>(brickMesh.vertices.size());
        brickMesh.vertices.push_back(dropVertex);
        sourceToSkirtBottomIndex[sourceVertexIndex] = bottomIndex;
        return bottomIndex;
    };

    for (const PerimeterDirectedEdgeEntry& edge : openBoundaryEdges) {
        if (weldedUnitNormals[edge.firstWeldedIdentifier].y < -0.35 &&
            weldedUnitNormals[edge.secondWeldedIdentifier].y < -0.35) {
            continue;
        }
        const glm::vec2 averageOutward =
            computeOutwardDirectionFromPerimeterMask(weldedPerimeterMasks[edge.firstWeldedIdentifier]) +
            computeOutwardDirectionFromPerimeterMask(weldedPerimeterMasks[edge.secondWeldedIdentifier]);
        const glm::dvec3 positionFirst(brickMesh.vertices[edge.firstSourceVertexIndex].positionChartMeters);
        const glm::dvec3 positionSecond(brickMesh.vertices[edge.secondSourceVertexIndex].positionChartMeters);
        const double deltaEast = positionSecond.x - positionFirst.x;
        const double deltaSouth = positionSecond.z - positionFirst.z;
        if (glm::dot(averageOutward, averageOutward) < 0.25f ||
            deltaEast * deltaEast + deltaSouth * deltaSouth < 1.0e-8) {
            continue;
        }
        const std::uint32_t firstBottom = acquireVerticalSkirtBottomVertex(edge.firstSourceVertexIndex);
        const std::uint32_t secondBottom = acquireVerticalSkirtBottomVertex(edge.secondSourceVertexIndex);
        const glm::dvec3 candidateNormal =
            glm::cross(glm::dvec3{0.0, -static_cast<double>(skirtDropMeters), 0.0}, positionSecond - positionFirst);
        const glm::dvec3 desiredOutward{static_cast<double>(averageOutward.x), 0.0,
                                        static_cast<double>(averageOutward.y)};
        if (glm::dot(candidateNormal, desiredOutward) >= 0.0) {
            brickMesh.triangleIndices.insert(brickMesh.triangleIndices.end(),
                                             {edge.firstSourceVertexIndex, firstBottom, edge.secondSourceVertexIndex,
                                              edge.secondSourceVertexIndex, firstBottom, secondBottom});
        } else {
            brickMesh.triangleIndices.insert(brickMesh.triangleIndices.end(),
                                             {edge.firstSourceVertexIndex, edge.secondSourceVertexIndex, firstBottom,
                                              edge.secondSourceVertexIndex, secondBottom, firstBottom});
        }
    }

    float minimumElevationMeters = std::numeric_limits<float>::infinity();
    float maximumElevationMeters = -std::numeric_limits<float>::infinity();
    for (const VolumetricTerrainVertex& vertex : brickMesh.vertices) {
        minimumElevationMeters = std::min(minimumElevationMeters, vertex.positionChartMeters.y);
        maximumElevationMeters = std::max(maximumElevationMeters, vertex.positionChartMeters.y);
    }
    brickMesh.minimumElevationMeters = std::isfinite(minimumElevationMeters) ? minimumElevationMeters : 0.0f;
    brickMesh.maximumElevationMeters = std::isfinite(maximumElevationMeters) ? maximumElevationMeters : 0.0f;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
