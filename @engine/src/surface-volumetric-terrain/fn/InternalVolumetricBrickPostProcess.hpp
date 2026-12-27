#pragma once

#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBoundaryTargets.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct QuantizedWeldedPositionKey {
    std::int64_t quantizedEast = 0;
    std::int64_t quantizedElevation = 0;
    std::int64_t quantizedSouth = 0;

    [[nodiscard]] friend bool operator==(const QuantizedWeldedPositionKey&,
                                         const QuantizedWeldedPositionKey&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const QuantizedWeldedPositionKey&,
                                          const QuantizedWeldedPositionKey&) noexcept = default;
};

struct WeldedDirectedEdgeRecord {
    std::uint32_t count = 0U;
    std::uint32_t firstSourceVertexIndex = 0U;
    std::uint32_t secondSourceVertexIndex = 0U;
};

// Welds crease-split vertices by canonical 1e-4 m quantization, projects all copies of each boundary vertex by one
// shared averaged normal displacement so >= 48-degree creases never tear open, extrudes skirts strictly along true
// topological open boundary edges (never interior crease edges), and refreshes post-skirt vertical elevation bounds.
inline void projectAndSealCoarseNeighborBoundaries(const VolumetricTerrainBrickKey& key,
                                                   const dualContouring::HermiteSampledGrid& sampledGrid,
                                                   const VolumetricTerrainColumnGrid& columnGrid,
                                                   VolumetricTerrainBrickMesh& brickMesh) {
    if (key.coarseEdgesMask == 0U || brickMesh.vertices.empty() || brickMesh.triangleIndices.size() < 3U) {
        return;
    }
    const double spacingMeters = sampledGrid.specification.cellSpacingMeters;
    const double minimumEast = static_cast<double>(key.originEastMeters);
    const double maximumEast = minimumEast + static_cast<double>(key.brickEdgeMeters);
    const double minimumSouth = static_cast<double>(key.originSouthMeters);
    const double maximumSouth = minimumSouth + static_cast<double>(key.brickEdgeMeters);
    const auto computeOutwardBoundaryDirection = [&](const glm::dvec3& positionChart) noexcept -> glm::vec2 {
        const auto edgeFlag = [&](std::uint8_t bit, bool matched) noexcept {
            return ((key.coarseEdgesMask & bit) != 0U && matched) ? 1.0f : 0.0f;
        };
        return {edgeFlag(surfaceExplorer::eastCoarseEdge, maximumEast - positionChart.x <= 1.05 * spacingMeters) -
                    edgeFlag(surfaceExplorer::westCoarseEdge, positionChart.x - minimumEast <= 0.05 * spacingMeters),
                edgeFlag(surfaceExplorer::southCoarseEdge, maximumSouth - positionChart.z <= 1.05 * spacingMeters) -
                    edgeFlag(surfaceExplorer::northCoarseEdge, positionChart.z - minimumSouth <= 0.05 * spacingMeters)};
    };

    constexpr double quantizationScalePerMeter = 10'000.0;
    const auto quantizeCoordinate = [](float value) noexcept -> std::int64_t {
        return static_cast<std::int64_t>(std::llround(static_cast<double>(value) * quantizationScalePerMeter));
    };
    const std::size_t originalVertexCount = brickMesh.vertices.size();
    std::map<QuantizedWeldedPositionKey, std::uint32_t> positionToWeldedIdentifier;
    std::vector<std::uint32_t> weldedVertexIdentifiers(originalVertexCount, 0U);
    std::vector<glm::dvec3> weldedPositions, weldedNormalSums;
    std::vector<std::uint32_t> weldedRepresentativeSourceIndices;
    weldedPositions.reserve(originalVertexCount);
    weldedNormalSums.reserve(originalVertexCount);
    weldedRepresentativeSourceIndices.reserve(originalVertexCount);

    for (std::size_t vertexIndex = 0U; vertexIndex < originalVertexCount; ++vertexIndex) {
        const VolumetricTerrainVertex& vertex = brickMesh.vertices[vertexIndex];
        const QuantizedWeldedPositionKey quantizedKey{quantizeCoordinate(vertex.positionChartMeters.x),
                                                      quantizeCoordinate(vertex.positionChartMeters.y),
                                                      quantizeCoordinate(vertex.positionChartMeters.z)};
        const auto [iterator, inserted] =
            positionToWeldedIdentifier.emplace(quantizedKey, static_cast<std::uint32_t>(weldedPositions.size()));
        if (inserted) {
            weldedPositions.emplace_back(vertex.positionChartMeters);
            weldedNormalSums.emplace_back(vertex.unitNormal);
            weldedRepresentativeSourceIndices.push_back(static_cast<std::uint32_t>(vertexIndex));
        } else {
            weldedNormalSums[iterator->second] += glm::dvec3(vertex.unitNormal);
        }
        weldedVertexIdentifiers[vertexIndex] = iterator->second;
    }

    const std::size_t weldedVertexCount = weldedPositions.size();
    std::vector<glm::dvec3> weldedUnitNormals(weldedVertexCount, glm::dvec3{0.0, 1.0, 0.0});
    std::vector<glm::vec2> weldedOutwardDirections(weldedVertexCount, glm::vec2{0.0f, 0.0f});
    std::vector<glm::vec3> weldedProjectionDisplacements(weldedVertexCount, glm::vec3{0.0f, 0.0f, 0.0f});
    for (std::size_t weldedIndex = 0U; weldedIndex < weldedVertexCount; ++weldedIndex) {
        const double normalLength = glm::length(weldedNormalSums[weldedIndex]);
        weldedUnitNormals[weldedIndex] =
            normalLength > 1.0e-8
                ? (weldedNormalSums[weldedIndex] / normalLength)
                : glm::dvec3(brickMesh.vertices[weldedRepresentativeSourceIndices[weldedIndex]].unitNormal);
        const glm::vec2 outwardDirection = computeOutwardBoundaryDirection(weldedPositions[weldedIndex]);
        weldedOutwardDirections[weldedIndex] = outwardDirection;
        if (glm::dot(outwardDirection, outwardDirection) < 0.25f) {
            continue;
        }
        if (key.brickEdgeMeters >= volumetricMaximumBrickEdgeMeters && !columnGrid.cornerColumns.empty()) {
            const VolumetricBedPlaneTarget bedTarget = sampleColumnGridBedPlaneDistanceAndNormal(
                columnGrid, sampledGrid.specification, weldedPositions[weldedIndex]);
            const double boundedOffset =
                std::clamp(bedTarget.signedDistanceMeters, -0.55 * spacingMeters, 0.55 * spacingMeters);
            weldedProjectionDisplacements[weldedIndex] = glm::vec3(-boundedOffset * bedTarget.unitNormal);
        } else {
            const double targetDistance =
                sampleCoarseSubgridSignedDistanceMeters(sampledGrid, weldedPositions[weldedIndex]);
            const double boundedOffset = std::clamp(targetDistance, -0.55 * spacingMeters, 0.55 * spacingMeters);
            weldedProjectionDisplacements[weldedIndex] = glm::vec3(-boundedOffset * weldedUnitNormals[weldedIndex]);
        }
    }
    for (std::size_t vertexIndex = 0U; vertexIndex < originalVertexCount; ++vertexIndex) {
        brickMesh.vertices[vertexIndex].positionChartMeters +=
            weldedProjectionDisplacements[weldedVertexIdentifiers[vertexIndex]];
    }

    std::map<std::pair<std::uint32_t, std::uint32_t>, WeldedDirectedEdgeRecord> directedWeldedEdgeCounts;
    for (std::size_t offset = 0U; offset + 2U < brickMesh.triangleIndices.size(); offset += 3U) {
        const std::array<std::uint32_t, 3U> sourceCorners{brickMesh.triangleIndices[offset],
                                                          brickMesh.triangleIndices[offset + 1U],
                                                          brickMesh.triangleIndices[offset + 2U]};
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const std::uint32_t firstSource = sourceCorners[slot];
            const std::uint32_t secondSource = sourceCorners[(slot + 1U) % 3U];
            const std::uint32_t firstWelded = weldedVertexIdentifiers[firstSource];
            const std::uint32_t secondWelded = weldedVertexIdentifiers[secondSource];
            if (firstWelded != secondWelded) {
                WeldedDirectedEdgeRecord& record = directedWeldedEdgeCounts[{firstWelded, secondWelded}];
                ++record.count;
                record.firstSourceVertexIndex = firstSource;
                record.secondSourceVertexIndex = secondSource;
            }
        }
    }

    const float overlapReachMeters = static_cast<float>(1.65 * spacingMeters);
    const float maximumLapLengthMeters = static_cast<float>(2.60 * spacingMeters);
    const float tuckInsetMeters = static_cast<float>(0.05 * spacingMeters);
    const float curtainDepthMeters = std::max(static_cast<float>(1.15 * spacingMeters), 0.28f);
    const auto buildLapVertex = [&](const VolumetricTerrainVertex& source, const glm::vec3& extrusionNormal,
                                    glm::vec2 outwardDirection) noexcept {
        VolumetricTerrainVertex lap = source;
        const glm::vec3 outwardHorizontal{outwardDirection.x, 0.0f, outwardDirection.y};
        const glm::vec3 tangentStep =
            outwardHorizontal - glm::dot(outwardHorizontal, extrusionNormal) * extrusionNormal;
        const float horizontalTangentLength = std::hypot(tangentStep.x, tangentStep.z);
        glm::vec3 displacement = horizontalTangentLength > 0.25f
                                     ? (tangentStep * (overlapReachMeters / std::max(horizontalTangentLength, 0.55f)))
                                     : (glm::normalize(outwardHorizontal) * overlapReachMeters);
        const float displacementLength = glm::length(displacement);
        if (displacementLength > maximumLapLengthMeters) {
            displacement *= (maximumLapLengthMeters / displacementLength);
        }
        lap.positionChartMeters += displacement - tuckInsetMeters * extrusionNormal;
        return lap;
    };
    const auto appendDoubleSidedQuad = [&](std::uint32_t firstIndex, std::uint32_t secondIndex,
                                           std::uint32_t thirdIndex, std::uint32_t fourthIndex) {
        brickMesh.triangleIndices.insert(brickMesh.triangleIndices.end(),
                                         {firstIndex, fourthIndex, thirdIndex, firstIndex, thirdIndex, secondIndex,
                                          firstIndex, thirdIndex, fourthIndex, firstIndex, secondIndex, thirdIndex});
    };

    for (const auto& [weldedEdge, record] : directedWeldedEdgeCounts) {
        if (record.count != 1U || directedWeldedEdgeCounts.contains({weldedEdge.second, weldedEdge.first})) {
            continue;
        }
        const glm::vec2 firstOutward = weldedOutwardDirections[weldedEdge.first];
        const glm::vec2 secondOutward = weldedOutwardDirections[weldedEdge.second];
        if (glm::dot(firstOutward, firstOutward) < 0.25f || glm::dot(secondOutward, secondOutward) < 0.25f) {
            continue;
        }
        const glm::vec3 firstExtrusionNormal = glm::vec3(weldedUnitNormals[weldedEdge.first]);
        const glm::vec3 secondExtrusionNormal = glm::vec3(weldedUnitNormals[weldedEdge.second]);
        VolumetricTerrainVertex firstLap =
            buildLapVertex(brickMesh.vertices[record.firstSourceVertexIndex], firstExtrusionNormal, firstOutward);
        VolumetricTerrainVertex secondLap =
            buildLapVertex(brickMesh.vertices[record.secondSourceVertexIndex], secondExtrusionNormal, secondOutward);
        VolumetricTerrainVertex firstDrop = firstLap;
        VolumetricTerrainVertex secondDrop = secondLap;
        firstDrop.positionChartMeters -= curtainDepthMeters * firstExtrusionNormal;
        secondDrop.positionChartMeters -= curtainDepthMeters * secondExtrusionNormal;
        const auto baseIndex = static_cast<std::uint32_t>(brickMesh.vertices.size());
        brickMesh.vertices.insert(brickMesh.vertices.end(), {firstLap, secondLap, firstDrop, secondDrop});
        appendDoubleSidedQuad(record.firstSourceVertexIndex, record.secondSourceVertexIndex, baseIndex + 1U, baseIndex);
        appendDoubleSidedQuad(baseIndex, baseIndex + 1U, baseIndex + 3U, baseIndex + 2U);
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
