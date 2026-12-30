#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr std::uint32_t invalidCellVertexIndex = std::numeric_limits<std::uint32_t>::max();

constexpr std::array<std::array<std::uint32_t, 3U>, 8U> cubeCornerOffsets{{
    {0U, 0U, 0U},
    {1U, 0U, 0U},
    {0U, 1U, 0U},
    {1U, 1U, 0U},
    {0U, 0U, 1U},
    {1U, 0U, 1U},
    {0U, 1U, 1U},
    {1U, 1U, 1U},
}};

constexpr std::array<std::array<std::uint32_t, 2U>, 12U> cubeEdgeCornerPairs{{
    {0U, 1U},
    {2U, 3U},
    {4U, 5U},
    {6U, 7U},
    {0U, 2U},
    {1U, 3U},
    {4U, 6U},
    {5U, 7U},
    {0U, 4U},
    {1U, 5U},
    {2U, 6U},
    {3U, 7U},
}};

inline void appendCollisionQuad(const JPH::VertexList& vertices, std::uint32_t indexZero, std::uint32_t indexOne,
                                std::uint32_t indexTwo, std::uint32_t indexThree, bool flipWinding,
                                JPH::IndexedTriangleList& trianglesOut) {
    if (indexZero == invalidCellVertexIndex || indexOne == invalidCellVertexIndex ||
        indexTwo == invalidCellVertexIndex || indexThree == invalidCellVertexIndex) {
        return;
    }
    const auto& vertexZero = vertices[indexZero];
    const auto& vertexOne = vertices[indexOne];
    const auto& vertexTwo = vertices[indexTwo];
    const auto& vertexThree = vertices[indexThree];
    const auto distanceSquared = [](const JPH::Float3& first, const JPH::Float3& second) noexcept {
        const float deltaX = first.x - second.x;
        const float deltaY = first.y - second.y;
        const float deltaZ = first.z - second.z;
        return deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
    };
    const bool splitZeroTwo = distanceSquared(vertexZero, vertexTwo) <= distanceSquared(vertexOne, vertexThree);
    if (!flipWinding) {
        if (splitZeroTwo) {
            trianglesOut.emplace_back(indexZero, indexOne, indexTwo);
            trianglesOut.emplace_back(indexZero, indexTwo, indexThree);
        } else {
            trianglesOut.emplace_back(indexZero, indexOne, indexThree);
            trianglesOut.emplace_back(indexOne, indexTwo, indexThree);
        }
    } else {
        if (splitZeroTwo) {
            trianglesOut.emplace_back(indexZero, indexTwo, indexOne);
            trianglesOut.emplace_back(indexZero, indexThree, indexTwo);
        } else {
            trianglesOut.emplace_back(indexZero, indexThree, indexOne);
            trianglesOut.emplace_back(indexOne, indexThree, indexTwo);
        }
    }
}

} // namespace

ExtractedCollisionShapeSummary buildSurfaceNetsCollisionShape(const LocalSignedDistanceCollisionField& field) {
    ExtractedCollisionShapeSummary summary{};
    if (!field.isReady()) {
        return summary;
    }

    const std::uint32_t samplesX = field.samplesX;
    const std::uint32_t samplesY = field.samplesY;
    const std::uint32_t cellsX = samplesX - 1U;
    const std::uint32_t cellsY = samplesY - 1U;
    const std::uint32_t cellsZ = field.samplesZ - 1U;
    const float spacing = static_cast<float>(field.voxelSpacingMeters);
    const std::size_t sampleCount = field.expectedSampleCount();
    const std::size_t cellCount =
        static_cast<std::size_t>(cellsX) * static_cast<std::size_t>(cellsY) * static_cast<std::size_t>(cellsZ);

    // Decode all binary16 grid values once into contiguous float storage (11x fewer decodes across Surface Nets).
    std::vector<float> decodedDistances(sampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        decodedDistances[sampleIndex] = decodeBinary16ToFloat(field.signedDistanceHalfValues[sampleIndex]);
    }
    const auto readCornerDistance = [&decodedDistances, samplesX, samplesY](std::uint32_t indexX, std::uint32_t indexY,
                                                                            std::uint32_t indexZ) noexcept -> float {
        const std::size_t flatIndex =
            (static_cast<std::size_t>(indexZ) * static_cast<std::size_t>(samplesY) + static_cast<std::size_t>(indexY)) *
                static_cast<std::size_t>(samplesX) +
            static_cast<std::size_t>(indexX);
        return decodedDistances[flatIndex];
    };

    std::vector<std::uint32_t> cellVertexIndices(cellCount, invalidCellVertexIndex);
    JPH::VertexList vertices;
    vertices.reserve(4096U);

    const auto cellFlatIndex = [cellsX, cellsY](std::uint32_t cellX, std::uint32_t cellY,
                                                std::uint32_t cellZ) noexcept -> std::size_t {
        return (static_cast<std::size_t>(cellZ) * static_cast<std::size_t>(cellsY) + static_cast<std::size_t>(cellY)) *
                   static_cast<std::size_t>(cellsX) +
               static_cast<std::size_t>(cellX);
    };

    for (std::uint32_t cellZ = 0U; cellZ < cellsZ; ++cellZ) {
        for (std::uint32_t cellY = 0U; cellY < cellsY; ++cellY) {
            for (std::uint32_t cellX = 0U; cellX < cellsX; ++cellX) {
                std::array<float, 8U> cornerValues{};
                std::uint32_t solidMask = 0U;
                for (std::uint32_t cornerIndex = 0U; cornerIndex < 8U; ++cornerIndex) {
                    const auto& offset = cubeCornerOffsets[cornerIndex];
                    const float value = readCornerDistance(cellX + offset[0U], cellY + offset[1U], cellZ + offset[2U]);
                    cornerValues[cornerIndex] = value;
                    if (value <= 0.0f) {
                        solidMask |= (1U << cornerIndex);
                    }
                }
                if (solidMask == 0U || solidMask == 255U) {
                    continue;
                }

                float sumLocalX = 0.0f;
                float sumLocalY = 0.0f;
                float sumLocalZ = 0.0f;
                std::uint32_t crossingCount = 0U;
                for (const auto& edge : cubeEdgeCornerPairs) {
                    const float firstValue = cornerValues[edge[0U]];
                    const float secondValue = cornerValues[edge[1U]];
                    if ((firstValue <= 0.0f) == (secondValue <= 0.0f)) {
                        continue;
                    }
                    const float denominator = firstValue - secondValue;
                    const float fraction =
                        std::abs(denominator) > 1.0e-7f ? std::clamp(firstValue / denominator, 0.0f, 1.0f) : 0.5f;
                    const auto& firstOffset = cubeCornerOffsets[edge[0U]];
                    const auto& secondOffset = cubeCornerOffsets[edge[1U]];
                    sumLocalX += static_cast<float>(firstOffset[0U]) +
                                 fraction * static_cast<float>(secondOffset[0U] - firstOffset[0U]);
                    sumLocalY += static_cast<float>(firstOffset[1U]) +
                                 fraction * static_cast<float>(secondOffset[1U] - firstOffset[1U]);
                    sumLocalZ += static_cast<float>(firstOffset[2U]) +
                                 fraction * static_cast<float>(secondOffset[2U] - firstOffset[2U]);
                    ++crossingCount;
                }
                if (crossingCount == 0U) {
                    continue;
                }
                const float inverseCount = 1.0f / static_cast<float>(crossingCount);
                cellVertexIndices[cellFlatIndex(cellX, cellY, cellZ)] = static_cast<std::uint32_t>(vertices.size());
                vertices.emplace_back((static_cast<float>(cellX) + sumLocalX * inverseCount) * spacing,
                                      (static_cast<float>(cellY) + sumLocalY * inverseCount) * spacing,
                                      (static_cast<float>(cellZ) + sumLocalZ * inverseCount) * spacing);
            }
        }
    }

    if (vertices.empty()) {
        return summary;
    }

    JPH::IndexedTriangleList triangles;
    triangles.reserve(vertices.size() * 2U);

    for (std::uint32_t gridZ = 1U; gridZ < cellsZ; ++gridZ) {
        for (std::uint32_t gridY = 1U; gridY < cellsY; ++gridY) {
            for (std::uint32_t gridX = 1U; gridX < cellsX; ++gridX) {
                const bool centerSolid = readCornerDistance(gridX, gridY, gridZ) <= 0.0f;

                // X-aligned edge from (gridX, gridY, gridZ) to (gridX + 1, gridY, gridZ): outward normal +X when
                // centerSolid is true.
                const bool plusXSolid = readCornerDistance(gridX + 1U, gridY, gridZ) <= 0.0f;
                if (centerSolid != plusXSolid) {
                    appendCollisionQuad(vertices, cellVertexIndices[cellFlatIndex(gridX, gridY - 1U, gridZ - 1U)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY, gridZ - 1U)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY, gridZ)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY - 1U, gridZ)], !centerSolid,
                                        triangles);
                }

                // Y-aligned edge from (gridX, gridY, gridZ) to (gridX, gridY + 1, gridZ): outward normal +Y when
                // centerSolid is true.
                const bool plusYSolid = readCornerDistance(gridX, gridY + 1U, gridZ) <= 0.0f;
                if (centerSolid != plusYSolid) {
                    appendCollisionQuad(vertices, cellVertexIndices[cellFlatIndex(gridX - 1U, gridY, gridZ - 1U)],
                                        cellVertexIndices[cellFlatIndex(gridX - 1U, gridY, gridZ)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY, gridZ)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY, gridZ - 1U)], !centerSolid,
                                        triangles);
                }

                // Z-aligned edge from (gridX, gridY, gridZ) to (gridX, gridY, gridZ + 1): outward normal +Z when
                // centerSolid is true.
                const bool plusZSolid = readCornerDistance(gridX, gridY, gridZ + 1U) <= 0.0f;
                if (centerSolid != plusZSolid) {
                    appendCollisionQuad(vertices, cellVertexIndices[cellFlatIndex(gridX - 1U, gridY - 1U, gridZ)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY - 1U, gridZ)],
                                        cellVertexIndices[cellFlatIndex(gridX, gridY, gridZ)],
                                        cellVertexIndices[cellFlatIndex(gridX - 1U, gridY, gridZ)], !centerSolid,
                                        triangles);
                }
            }
        }
    }

    if (triangles.empty()) {
        return summary;
    }

    JPH::MeshShapeSettings meshSettings(std::move(vertices), std::move(triangles));
    meshSettings.mActiveEdgeCosThresholdAngle = 0.9961947f;
    const JPH::ShapeSettings::ShapeResult created = meshSettings.Create();
    if (!created.IsValid()) {
        return summary;
    }
    summary.shape = created.Get();
    summary.vertexCount = meshSettings.mTriangleVertices.size();
    summary.triangleCount = meshSettings.mIndexedTriangles.size();
    return summary;
}

} // namespace derivean::engine::surfaceExplorer
