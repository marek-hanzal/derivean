#pragma once

#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <map>
#include <numbers>
#include <utility>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

[[nodiscard]] inline const std::array<glm::vec3, volumetricAmbientOcclusionRayCount>&
readFibonacciHemisphereRaysFloat() noexcept {
    static const std::array<glm::vec3, volumetricAmbientOcclusionRayCount> directions = [] {
        std::array<glm::vec3, volumetricAmbientOcclusionRayCount> table{};
        constexpr double goldenAngleRadians = 2.39996322972865332;
        for (std::size_t rayIndex = 0U; rayIndex < volumetricAmbientOcclusionRayCount; ++rayIndex) {
            const double normalizedIndex =
                (static_cast<double>(rayIndex) + 0.5) / static_cast<double>(volumetricAmbientOcclusionRayCount);
            const double elevationZ = 0.14 + 0.82 * normalizedIndex;
            const double planarRadius = std::sqrt(std::max(0.0, 1.0 - elevationZ * elevationZ));
            const double azimuthRadians = static_cast<double>(rayIndex) * goldenAngleRadians;
            table[rayIndex] =
                glm::vec3{static_cast<float>(planarRadius * std::cos(azimuthRadians)),
                          static_cast<float>(planarRadius * std::sin(azimuthRadians)), static_cast<float>(elevationZ)};
        }
        return table;
    }();
    return directions;
}

// Evaluates 12-ray Fibonacci hemisphere 3D volumetric ambient occlusion via O(1) float L1-cache trilinear lookups
// inside the already-sampled 18^3 signed-distance grid (zero extra SDF evaluations).
[[nodiscard]] inline float evaluateBakedVolumetricAmbientOcclusionFast(
    const float* cornerDistancesFloat, const dualContouring::DualContouringGridSpecification& specification,
    glm::vec3 positionChartMeters, glm::vec3 unitNormal) noexcept {
    const float voxelSpacingMeters = static_cast<float>(specification.cellSpacingMeters);
    const float inverseSpacing = 1.0f / voxelSpacingMeters;
    const float upperGridX = static_cast<float>(specification.cellCountX) - 1.0e-4f;
    const float upperGridY = static_cast<float>(specification.cellCountY) - 1.0e-4f;
    const float upperGridZ = static_cast<float>(specification.cellCountZ) - 1.0e-4f;
    const std::size_t strideY = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t strideZ = strideY * (static_cast<std::size_t>(specification.cellCountY) + 1U);
    const glm::vec3 baseGridPosition = (positionChartMeters - glm::vec3(specification.originMeters)) * inverseSpacing;

    const glm::vec3 helperAxis =
        std::abs(unitNormal.y) < 0.9f ? glm::vec3{0.0f, 1.0f, 0.0f} : glm::vec3{1.0f, 0.0f, 0.0f};
    const glm::vec3 tangentFirst = glm::normalize(glm::cross(helperAxis, unitNormal));
    const glm::vec3 tangentSecond = glm::cross(unitNormal, tangentFirst);
    constexpr std::array<float, 2U> probeStepMultipliers{0.75f, 2.25f};
    const float minimumClearance = 0.12f * voxelSpacingMeters;
    const float surfaceBias = 0.04f * voxelSpacingMeters;

    float visibilityAccumulator = 0.0f;
    const auto& localRays = readFibonacciHemisphereRaysFloat();
    for (const glm::vec3& localRay : localRays) {
        const glm::vec3 worldRay = localRay.x * tangentFirst + localRay.y * tangentSecond + localRay.z * unitNormal;
        float rayVisibility = 1.0f;
        for (const float stepMultiplier : probeStepMultipliers) {
            const float gridX = std::clamp(baseGridPosition.x + stepMultiplier * worldRay.x, 0.0f, upperGridX);
            const float gridY = std::clamp(baseGridPosition.y + stepMultiplier * worldRay.y, 0.0f, upperGridY);
            const float gridZ = std::clamp(baseGridPosition.z + stepMultiplier * worldRay.z, 0.0f, upperGridZ);
            const auto indexX0 = static_cast<std::uint32_t>(gridX);
            const auto indexY0 = static_cast<std::uint32_t>(gridY);
            const auto indexZ0 = static_cast<std::uint32_t>(gridZ);
            const float fractionX = gridX - static_cast<float>(indexX0);
            const float fractionY = gridY - static_cast<float>(indexY0);
            const float fractionZ = gridZ - static_cast<float>(indexZ0);
            const float* values = cornerDistancesFloat + static_cast<std::size_t>(indexZ0) * strideZ +
                                  static_cast<std::size_t>(indexY0) * strideY + static_cast<std::size_t>(indexX0);
            const float edge00 = values[0U] + fractionX * (values[1U] - values[0U]);
            const float edge10 = values[strideY] + fractionX * (values[strideY + 1U] - values[strideY]);
            const float edge01 = values[strideZ] + fractionX * (values[strideZ + 1U] - values[strideZ]);
            const float edge11 =
                values[strideZ + strideY] + fractionX * (values[strideZ + strideY + 1U] - values[strideZ + strideY]);
            const float lowerFace = edge00 + fractionY * (edge10 - edge00);
            const float upperFace = edge01 + fractionY * (edge11 - edge01);
            const float sampledDistanceMeters = lowerFace + fractionZ * (upperFace - lowerFace);
            const float expectedClearanceMeters =
                std::max(stepMultiplier * voxelSpacingMeters * localRay.z, minimumClearance);
            const float stepClearance =
                std::clamp((sampledDistanceMeters + surfaceBias) / expectedClearanceMeters, 0.0f, 1.0f);
            rayVisibility = std::min(rayVisibility, stepClearance);
        }
        visibilityAccumulator += rayVisibility;
    }
    return std::clamp(visibilityAccumulator / static_cast<float>(volumetricAmbientOcclusionRayCount), 0.08f, 1.0f);
}

// Samples the 2h-strided coarse odd-corner subgrid (corners 1, 3, 5, ..., 17 matching a 2x-coarser neighbor brick).
[[nodiscard]] inline double sampleCoarseSubgridSignedDistanceMeters(
    const dualContouring::HermiteSampledGrid& sampledGrid, glm::dvec3 pointChartMeters) noexcept {
    const auto& specification = sampledGrid.specification;
    const double coarseSpacing = 2.0 * specification.cellSpacingMeters;
    const double inverseCoarse = 1.0 / coarseSpacing;
    const glm::dvec3 coarseOrigin = specification.originMeters + glm::dvec3{specification.cellSpacingMeters};
    constexpr std::uint32_t coarseCells = volumetricBrickCellsPerSide / 2U;
    const double coordinateX =
        std::clamp((pointChartMeters.x - coarseOrigin.x) * inverseCoarse, 0.0, static_cast<double>(coarseCells));
    const double coordinateY =
        std::clamp((pointChartMeters.y - coarseOrigin.y) * inverseCoarse, 0.0, static_cast<double>(coarseCells));
    const double coordinateZ =
        std::clamp((pointChartMeters.z - coarseOrigin.z) * inverseCoarse, 0.0, static_cast<double>(coarseCells));
    const auto cellX = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(coordinateX)), coarseCells - 1U);
    const auto cellY = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(coordinateY)), coarseCells - 1U);
    const auto cellZ = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(coordinateZ)), coarseCells - 1U);
    const double fractionX = coordinateX - static_cast<double>(cellX);
    const double fractionY = coordinateY - static_cast<double>(cellY);
    const double fractionZ = coordinateZ - static_cast<double>(cellZ);
    const auto readCoarseCorner = [&](std::uint32_t offsetX, std::uint32_t offsetY, std::uint32_t offsetZ) noexcept {
        return sampledGrid.cornerSignedDistancesMeters[dualContouring::computeCornerLinearIndex(
            specification, 1U + 2U * (cellX + offsetX), 1U + 2U * (cellY + offsetY), 1U + 2U * (cellZ + offsetZ))];
    };
    const auto mixScalar = [](double lowerValue, double upperValue, double fraction) noexcept {
        return lowerValue + fraction * (upperValue - lowerValue);
    };
    const double lowerFace =
        mixScalar(mixScalar(readCoarseCorner(0U, 0U, 0U), readCoarseCorner(1U, 0U, 0U), fractionX),
                  mixScalar(readCoarseCorner(0U, 1U, 0U), readCoarseCorner(1U, 1U, 0U), fractionX), fractionY);
    const double upperFace =
        mixScalar(mixScalar(readCoarseCorner(0U, 0U, 1U), readCoarseCorner(1U, 0U, 1U), fractionX),
                  mixScalar(readCoarseCorner(0U, 1U, 1U), readCoarseCorner(1U, 1U, 1U), fractionX), fractionY);
    return mixScalar(lowerFace, upperFace, fractionZ);
}

// Projects fine-LOD boundary vertices onto the 2h-strided coarse neighbor isosurface and appends a double-sided
// tangent-plane lap + inward curtain skirt along masked coarse and perimeter edges to seal both the 0.5h horizontal
// Dual-Contouring cell offset across 2:1 LOD transitions and vertical cliff elevation steps with zero sky pinholes.
inline void projectAndSealCoarseNeighborBoundaries(const VolumetricTerrainBrickKey& key,
                                                   const dualContouring::HermiteSampledGrid& sampledGrid,
                                                   VolumetricTerrainBrickMesh& brickMesh) {
    if (key.coarseEdgesMask == 0U || brickMesh.vertices.empty() || brickMesh.triangleIndices.size() < 3U) {
        return;
    }
    const double spacingMeters = sampledGrid.specification.cellSpacingMeters;
    const double lowSideBandMeters = 0.05 * spacingMeters;
    const double highSideBandMeters = 1.05 * spacingMeters;
    const double maximumShiftMeters = 0.55 * spacingMeters;
    const double minimumEast = static_cast<double>(key.originEastMeters);
    const double maximumEast = minimumEast + static_cast<double>(key.brickEdgeMeters);
    const double minimumSouth = static_cast<double>(key.originSouthMeters);
    const double maximumSouth = minimumSouth + static_cast<double>(key.brickEdgeMeters);

    const auto computeOutwardBoundaryDirection = [&](const glm::vec3& positionChart) noexcept -> glm::vec2 {
        const double east = static_cast<double>(positionChart.x);
        const double south = static_cast<double>(positionChart.z);
        const auto edgeFlag = [&](std::uint8_t bit, bool matched) noexcept {
            return ((key.coarseEdgesMask & bit) != 0U && matched) ? 1.0f : 0.0f;
        };
        return {edgeFlag(surfaceExplorer::eastCoarseEdge, maximumEast - east <= highSideBandMeters) -
                    edgeFlag(surfaceExplorer::westCoarseEdge, east - minimumEast <= lowSideBandMeters),
                edgeFlag(surfaceExplorer::southCoarseEdge, maximumSouth - south <= highSideBandMeters) -
                    edgeFlag(surfaceExplorer::northCoarseEdge, south - minimumSouth <= lowSideBandMeters)};
    };

    std::vector<glm::vec2> boundaryOutwardDirections(brickMesh.vertices.size(), glm::vec2{0.0f, 0.0f});
    for (std::size_t vertexIndex = 0U; vertexIndex < brickMesh.vertices.size(); ++vertexIndex) {
        VolumetricTerrainVertex& vertex = brickMesh.vertices[vertexIndex];
        const glm::vec2 outwardDirection = computeOutwardBoundaryDirection(vertex.positionChartMeters);
        if (glm::dot(outwardDirection, outwardDirection) < 0.25f) {
            continue;
        }
        boundaryOutwardDirections[vertexIndex] = outwardDirection;
        glm::dvec3 projectedPosition = glm::dvec3(vertex.positionChartMeters);
        const glm::dvec3 normal = glm::dvec3(vertex.unitNormal);
        const double coarseDistance = sampleCoarseSubgridSignedDistanceMeters(sampledGrid, projectedPosition);
        const double boundedOffset = std::clamp(coarseDistance, -maximumShiftMeters, maximumShiftMeters);
        projectedPosition -= boundedOffset * normal;
        vertex.positionChartMeters = glm::vec3(projectedPosition);
    }

    std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> directedEdgeCounts;
    for (std::size_t offset = 0U; offset + 2U < brickMesh.triangleIndices.size(); offset += 3U) {
        const std::array<std::uint32_t, 3U> corners{
            brickMesh.triangleIndices[offset],
            brickMesh.triangleIndices[offset + 1U],
            brickMesh.triangleIndices[offset + 2U],
        };
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            ++directedEdgeCounts[{corners[slot], corners[(slot + 1U) % 3U]}];
        }
    }

    const float overlapReachMeters = static_cast<float>(1.65 * spacingMeters);
    const float maximumLapLengthMeters = static_cast<float>(2.60 * spacingMeters);
    const float tuckInsetMeters = static_cast<float>(0.05 * spacingMeters);
    const float curtainDepthMeters = std::max(static_cast<float>(1.15 * spacingMeters), 0.28f);
    const auto buildLapVertex = [&](const VolumetricTerrainVertex& source, glm::vec2 outwardDirection) noexcept {
        VolumetricTerrainVertex lap = source;
        const glm::vec3 outwardHorizontal{outwardDirection.x, 0.0f, outwardDirection.y};
        const glm::vec3 tangentStep =
            outwardHorizontal - glm::dot(outwardHorizontal, source.unitNormal) * source.unitNormal;
        const float horizontalTangentLength = std::hypot(tangentStep.x, tangentStep.z);
        glm::vec3 displacement = horizontalTangentLength > 0.25f
                                     ? (tangentStep * (overlapReachMeters / std::max(horizontalTangentLength, 0.55f)))
                                     : (glm::normalize(outwardHorizontal) * overlapReachMeters);
        const float displacementLength = glm::length(displacement);
        if (displacementLength > maximumLapLengthMeters) {
            displacement *= (maximumLapLengthMeters / displacementLength);
        }
        lap.positionChartMeters += displacement - tuckInsetMeters * source.unitNormal;
        return lap;
    };
    const auto appendDoubleSidedQuad = [&](std::uint32_t firstIndex, std::uint32_t secondIndex,
                                           std::uint32_t thirdIndex, std::uint32_t fourthIndex) {
        brickMesh.triangleIndices.insert(brickMesh.triangleIndices.end(),
                                         {firstIndex, fourthIndex, thirdIndex, firstIndex, thirdIndex, secondIndex,
                                          firstIndex, thirdIndex, fourthIndex, firstIndex, secondIndex, thirdIndex});
    };

    for (const auto& [edge, count] : directedEdgeCounts) {
        if (count != 1U || directedEdgeCounts.contains({edge.second, edge.first})) {
            continue;
        }
        const glm::vec2 firstOutward = boundaryOutwardDirections[edge.first];
        const glm::vec2 secondOutward = boundaryOutwardDirections[edge.second];
        if (glm::dot(firstOutward, firstOutward) < 0.25f || glm::dot(secondOutward, secondOutward) < 0.25f) {
            continue;
        }
        VolumetricTerrainVertex firstLap = buildLapVertex(brickMesh.vertices[edge.first], firstOutward);
        VolumetricTerrainVertex secondLap = buildLapVertex(brickMesh.vertices[edge.second], secondOutward);
        VolumetricTerrainVertex firstDrop = firstLap;
        VolumetricTerrainVertex secondDrop = secondLap;
        firstDrop.positionChartMeters -= curtainDepthMeters * firstDrop.unitNormal;
        secondDrop.positionChartMeters -= curtainDepthMeters * secondDrop.unitNormal;
        const auto baseIndex = static_cast<std::uint32_t>(brickMesh.vertices.size());
        brickMesh.vertices.insert(brickMesh.vertices.end(), {firstLap, secondLap, firstDrop, secondDrop});
        appendDoubleSidedQuad(edge.first, edge.second, baseIndex + 1U, baseIndex);
        appendDoubleSidedQuad(baseIndex, baseIndex + 1U, baseIndex + 3U, baseIndex + 2U);
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
