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
        const double outwardStepMeters = 0.02 * spacingMeters;
        const glm::dvec3 horizontalOutward{static_cast<double>(outwardDirection.x) * outwardStepMeters, 0.0,
                                           static_cast<double>(outwardDirection.y) * outwardStepMeters};
        if (key.brickEdgeMeters >= volumetricMaximumBrickEdgeMeters && !columnGrid.cornerColumns.empty()) {
            const glm::dvec3 shiftedPosition = weldedPositions[weldedIndex] + horizontalOutward;
            const VolumetricBedPlaneTarget bedTarget =
                sampleColumnGridBedPlaneDistanceAndNormal(columnGrid, sampledGrid.specification, shiftedPosition);
            const double boundedOffset =
                std::clamp(bedTarget.signedDistanceMeters, -0.55 * spacingMeters, 0.55 * spacingMeters);
            weldedProjectionDisplacements[weldedIndex] =
                glm::vec3(horizontalOutward - boundedOffset * bedTarget.unitNormal);
        } else {
            const double targetDistance =
                sampleCoarseSubgridSignedDistanceMeters(sampledGrid, weldedPositions[weldedIndex]);
            const double boundedOffset = std::clamp(targetDistance, -0.55 * spacingMeters, 0.55 * spacingMeters);
            const glm::dvec3& unitNormal = weldedUnitNormals[weldedIndex];
            glm::dvec3 displacement = -boundedOffset * unitNormal;
            if (std::abs(unitNormal.y) > 0.25) {
                const double tangentElevationStep = std::clamp(
                    -(unitNormal.x * horizontalOutward.x + unitNormal.z * horizontalOutward.z) / unitNormal.y,
                    -2.0 * outwardStepMeters, 2.0 * outwardStepMeters);
                displacement += glm::dvec3{horizontalOutward.x, tangentElevationStep, horizontalOutward.z};
            } else {
                displacement += horizontalOutward;
            }
            weldedProjectionDisplacements[weldedIndex] = glm::vec3(displacement);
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

    // Extrude a strictly vertical downward drop skirt along open coarse-neighbor boundary edges after the subtle
    // tangent-aligned outward overlap above so reversed-Z rasterization never opens 1px black slits on 2:1 seams.
    const float skirtDropMeters = static_cast<float>(std::clamp(0.55 * spacingMeters, 0.15, 6.0));
    std::map<std::uint32_t, std::uint32_t> sourceToSkirtBottomIndex;
    const auto acquireVerticalSkirtBottomVertex = [&](std::uint32_t sourceVertexIndex) -> std::uint32_t {
        if (const auto iterator = sourceToSkirtBottomIndex.find(sourceVertexIndex);
            iterator != sourceToSkirtBottomIndex.end()) {
            return iterator->second;
        }
        VolumetricTerrainVertex dropVertex = brickMesh.vertices[sourceVertexIndex];
        dropVertex.positionChartMeters.y -= skirtDropMeters;
        const auto bottomIndex = static_cast<std::uint32_t>(brickMesh.vertices.size());
        brickMesh.vertices.push_back(dropVertex);
        sourceToSkirtBottomIndex.emplace(sourceVertexIndex, bottomIndex);
        return bottomIndex;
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
        const std::uint32_t firstTop = record.firstSourceVertexIndex;
        const std::uint32_t secondTop = record.secondSourceVertexIndex;
        const std::uint32_t firstBottom = acquireVerticalSkirtBottomVertex(firstTop);
        const std::uint32_t secondBottom = acquireVerticalSkirtBottomVertex(secondTop);

        const glm::dvec3 positionFirst(brickMesh.vertices[firstTop].positionChartMeters);
        const glm::dvec3 positionSecond(brickMesh.vertices[secondTop].positionChartMeters);
        const glm::dvec3 positionFirstDrop{positionFirst.x, positionFirst.y - static_cast<double>(skirtDropMeters),
                                           positionFirst.z};
        const glm::dvec3 candidateNormal = glm::cross(positionFirstDrop - positionFirst, positionSecond - positionFirst);
        const glm::vec2 averageOutward = firstOutward + secondOutward;
        const glm::dvec3 desiredOutward{static_cast<double>(averageOutward.x), 0.0,
                                        static_cast<double>(averageOutward.y)};
        if (glm::dot(candidateNormal, desiredOutward) >= 0.0) {
            brickMesh.triangleIndices.insert(brickMesh.triangleIndices.end(),
                                             {firstTop, firstBottom, secondTop, secondTop, firstBottom, secondBottom});
        } else {
            brickMesh.triangleIndices.insert(brickMesh.triangleIndices.end(),
                                             {firstTop, secondTop, firstBottom, secondTop, secondBottom, firstBottom});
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
