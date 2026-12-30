#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <span>
#include <vector>

namespace derivean::render::archetypeInstances::detail {

struct ChartSurfaceSupportSample {
    double elevationMeters = 0.0;
    glm::vec3 chartNormalUnit{0.0f, 1.0f, 0.0f};
    bool valid = false;
};

// Flat 16x16 compressed-sparse-row spatial bin index over upward-facing Dual Contouring triangles.
struct VolumetricSurfaceSupportBinGrid {
    static constexpr int binResolutionPerSide = 16;
    static constexpr std::size_t totalBinCount = static_cast<std::size_t>(binResolutionPerSide * binResolutionPerSide);

    struct PrecomputedSupportTriangle {
        float pointZeroEast = 0.0f;
        float pointZeroElevation = 0.0f;
        float pointZeroSouth = 0.0f;
        float deltaOneElevation = 0.0f;
        float deltaTwoElevation = 0.0f;
        float edgeOneEast = 0.0f;
        float edgeOneSouth = 0.0f;
        float edgeTwoEast = 0.0f;
        float edgeTwoSouth = 0.0f;
        float inverseDeterminant = 0.0f;
        float minimumEast = 0.0f;
        float maximumEast = 0.0f;
        float minimumSouth = 0.0f;
        float maximumSouth = 0.0f;
        glm::vec3 faceNormalUnit{0.0f, 1.0f, 0.0f};
    };

    float originEastMeters = 0.0f;
    float originSouthMeters = 0.0f;
    float inverseBinWidthEast = 1.0f;
    float inverseBinWidthSouth = 1.0f;
    std::array<std::uint32_t, totalBinCount + 1U> binOffsets{};
    std::array<std::uint32_t, totalBinCount> binWriteCursors{};
    std::vector<PrecomputedSupportTriangle> upwardTriangles;
    std::vector<std::uint32_t> binnedTriangleIndices;

    const world::VolumetricTerrainGpuVertex* cachedVertexPointer = nullptr;
    std::size_t cachedVertexCount = 0U;
    const std::uint16_t* cachedIndexPointer = nullptr;
    std::size_t cachedIndexCount = 0U;
    std::size_t cachedSubDrawCount = 0U;

    [[nodiscard]] static int clampBinCoordinate(float value) noexcept {
        return std::clamp(static_cast<int>(std::floor(value)), 0, binResolutionPerSide - 1);
    }

    void build(std::span<const world::VolumetricTerrainGpuVertex> vertices,
               std::span<const std::uint16_t> paddedIndices, std::span<const VolumetricSupportSubDrawRange> subDraws,
               float explicitMinimumEast = std::numeric_limits<float>::quiet_NaN(),
               float explicitMinimumSouth = std::numeric_limits<float>::quiet_NaN(), float explicitEdgeMeters = 0.0f) {
        upwardTriangles.clear();
        binnedTriangleIndices.clear();
        binOffsets.fill(0U);
        cachedVertexPointer = vertices.data();
        cachedVertexCount = vertices.size();
        cachedIndexPointer = paddedIndices.data();
        cachedIndexCount = paddedIndices.size();
        cachedSubDrawCount = subDraws.size();
        if (vertices.empty() || paddedIndices.empty() || subDraws.empty()) {
            return;
        }

        float boundsMinimumEast = std::numeric_limits<float>::infinity();
        float boundsMaximumEast = -std::numeric_limits<float>::infinity();
        float boundsMinimumSouth = std::numeric_limits<float>::infinity();
        float boundsMaximumSouth = -std::numeric_limits<float>::infinity();

        for (const VolumetricSupportSubDrawRange& subDraw : subDraws) {
            for (std::uint32_t localIndex = 0U; localIndex + 2U < subDraw.triangleIndexCount; localIndex += 3U) {
                const std::size_t indexBase = static_cast<std::size_t>(subDraw.localFirstIndex) + localIndex;
                if (indexBase + 2U >= paddedIndices.size()) {
                    break;
                }
                const std::size_t vertexIndexZero =
                    static_cast<std::size_t>(subDraw.localFirstVertex) + paddedIndices[indexBase];
                const std::size_t vertexIndexOne =
                    static_cast<std::size_t>(subDraw.localFirstVertex) + paddedIndices[indexBase + 1U];
                const std::size_t vertexIndexTwo =
                    static_cast<std::size_t>(subDraw.localFirstVertex) + paddedIndices[indexBase + 2U];
                if (vertexIndexZero >= vertices.size() || vertexIndexOne >= vertices.size() ||
                    vertexIndexTwo >= vertices.size()) {
                    continue;
                }
                const glm::vec3 pointZero(vertices[vertexIndexZero].positionChartAndPackedMaterial);
                const glm::vec3 pointOne(vertices[vertexIndexOne].positionChartAndPackedMaterial);
                const glm::vec3 pointTwo(vertices[vertexIndexTwo].positionChartAndPackedMaterial);
                const float edgeOneEast = pointOne.x - pointZero.x;
                const float edgeOneSouth = pointOne.z - pointZero.z;
                const float edgeTwoEast = pointTwo.x - pointZero.x;
                const float edgeTwoSouth = pointTwo.z - pointZero.z;
                const float determinant = edgeOneEast * edgeTwoSouth - edgeTwoEast * edgeOneSouth;
                if (std::abs(determinant) <= 1.0e-7f) {
                    continue;
                }
                const glm::vec3 faceCross = glm::cross(pointOne - pointZero, pointTwo - pointZero);
                const float faceLengthSquared = glm::dot(faceCross, faceCross);
                if (!(faceLengthSquared > 1.0e-12f)) {
                    continue;
                }
                glm::vec3 faceNormal = faceCross * (1.0f / std::sqrt(faceLengthSquared));
                if (faceNormal.y < 0.0f) {
                    faceNormal = -faceNormal;
                }
                if (faceNormal.y < archetypeInstanceMinimumSupportNormalUp) {
                    continue;
                }
                const float minimumEast = std::min({pointZero.x, pointOne.x, pointTwo.x});
                const float maximumEast = std::max({pointZero.x, pointOne.x, pointTwo.x});
                const float minimumSouth = std::min({pointZero.z, pointOne.z, pointTwo.z});
                const float maximumSouth = std::max({pointZero.z, pointOne.z, pointTwo.z});
                boundsMinimumEast = std::min(boundsMinimumEast, minimumEast);
                boundsMaximumEast = std::max(boundsMaximumEast, maximumEast);
                boundsMinimumSouth = std::min(boundsMinimumSouth, minimumSouth);
                boundsMaximumSouth = std::max(boundsMaximumSouth, maximumSouth);
                upwardTriangles.push_back(PrecomputedSupportTriangle{
                    pointZero.x, pointZero.y, pointZero.z, pointOne.y - pointZero.y, pointTwo.y - pointZero.y,
                    edgeOneEast, edgeOneSouth, edgeTwoEast, edgeTwoSouth, 1.0f / determinant, minimumEast, maximumEast,
                    minimumSouth, maximumSouth, faceNormal});
            }
        }
        if (upwardTriangles.empty()) {
            return;
        }

        const bool hasExplicitBounds =
            std::isfinite(explicitMinimumEast) && std::isfinite(explicitMinimumSouth) && explicitEdgeMeters > 0.0f;
        originEastMeters = hasExplicitBounds ? std::min(explicitMinimumEast, boundsMinimumEast) : boundsMinimumEast;
        originSouthMeters = hasExplicitBounds ? std::min(explicitMinimumSouth, boundsMinimumSouth) : boundsMinimumSouth;
        const float maximumBoundEast = hasExplicitBounds
                                           ? std::max(explicitMinimumEast + explicitEdgeMeters, boundsMaximumEast)
                                           : boundsMaximumEast;
        const float maximumBoundSouth = hasExplicitBounds
                                            ? std::max(explicitMinimumSouth + explicitEdgeMeters, boundsMaximumSouth)
                                            : boundsMaximumSouth;
        inverseBinWidthEast =
            static_cast<float>(binResolutionPerSide) / std::max(maximumBoundEast - originEastMeters, 1.0e-3f);
        inverseBinWidthSouth =
            static_cast<float>(binResolutionPerSide) / std::max(maximumBoundSouth - originSouthMeters, 1.0e-3f);

        const auto visitCoveredBins = [&](const PrecomputedSupportTriangle& triangle, auto&& visitSlot) noexcept {
            const int minimumBinEast =
                clampBinCoordinate((triangle.minimumEast - originEastMeters) * inverseBinWidthEast);
            const int maximumBinEast =
                clampBinCoordinate((triangle.maximumEast - originEastMeters) * inverseBinWidthEast);
            const int minimumBinSouth =
                clampBinCoordinate((triangle.minimumSouth - originSouthMeters) * inverseBinWidthSouth);
            const int maximumBinSouth =
                clampBinCoordinate((triangle.maximumSouth - originSouthMeters) * inverseBinWidthSouth);
            for (int binSouth = minimumBinSouth; binSouth <= maximumBinSouth; ++binSouth) {
                for (int binEast = minimumBinEast; binEast <= maximumBinEast; ++binEast) {
                    visitSlot(static_cast<std::size_t>(binSouth * binResolutionPerSide + binEast));
                }
            }
        };

        std::array<std::uint32_t, totalBinCount> binCounts{};
        for (const PrecomputedSupportTriangle& triangle : upwardTriangles) {
            visitCoveredBins(triangle, [&](std::size_t binSlot) noexcept {
                ++binCounts[binSlot];
            });
        }
        std::uint32_t runningOffset = 0U;
        for (std::size_t binIndex = 0U; binIndex < totalBinCount; ++binIndex) {
            binOffsets[binIndex] = runningOffset;
            binWriteCursors[binIndex] = runningOffset;
            runningOffset += binCounts[binIndex];
        }
        binOffsets[totalBinCount] = runningOffset;
        binnedTriangleIndices.resize(runningOffset);
        for (std::uint32_t triangleIndex = 0U; triangleIndex < static_cast<std::uint32_t>(upwardTriangles.size());
             ++triangleIndex) {
            visitCoveredBins(upwardTriangles[triangleIndex], [&](std::size_t binSlot) noexcept {
                binnedTriangleIndices[binWriteCursors[binSlot]++] = triangleIndex;
            });
        }
    }

    [[nodiscard]] ChartSurfaceSupportSample sample(double chartEastMeters, double chartSouthMeters) const noexcept {
        ChartSurfaceSupportSample bestSample{};
        if (upwardTriangles.empty()) {
            return bestSample;
        }
        bestSample.elevationMeters = -std::numeric_limits<double>::infinity();
        const float queryEast = static_cast<float>(chartEastMeters);
        const float querySouth = static_cast<float>(chartSouthMeters);
        const int binEast = clampBinCoordinate((queryEast - originEastMeters) * inverseBinWidthEast);
        const int binSouth = clampBinCoordinate((querySouth - originSouthMeters) * inverseBinWidthSouth);
        const std::size_t binSlot = static_cast<std::size_t>(binSouth * binResolutionPerSide + binEast);
        for (std::uint32_t cursor = binOffsets[binSlot]; cursor < binOffsets[binSlot + 1U]; ++cursor) {
            const PrecomputedSupportTriangle& triangle = upwardTriangles[binnedTriangleIndices[cursor]];
            if (queryEast < triangle.minimumEast || queryEast > triangle.maximumEast ||
                querySouth < triangle.minimumSouth || querySouth > triangle.maximumSouth) {
                continue;
            }
            const float deltaEast = queryEast - triangle.pointZeroEast;
            const float deltaSouth = querySouth - triangle.pointZeroSouth;
            const float weightOne =
                (deltaEast * triangle.edgeTwoSouth - triangle.edgeTwoEast * deltaSouth) * triangle.inverseDeterminant;
            const float weightTwo =
                (triangle.edgeOneEast * deltaSouth - deltaEast * triangle.edgeOneSouth) * triangle.inverseDeterminant;
            if (weightOne < -1.0e-4f || weightTwo < -1.0e-4f || (weightOne + weightTwo) > 1.0001f) {
                continue;
            }
            const double elevationMeters =
                static_cast<double>(triangle.pointZeroElevation + weightOne * triangle.deltaOneElevation +
                                    weightTwo * triangle.deltaTwoElevation);
            if (elevationMeters > bestSample.elevationMeters) {
                bestSample.elevationMeters = elevationMeters;
                bestSample.chartNormalUnit = triangle.faceNormalUnit;
                bestSample.valid = true;
            }
        }
        return bestSample;
    }
};

} // namespace derivean::render::archetypeInstances::detail
