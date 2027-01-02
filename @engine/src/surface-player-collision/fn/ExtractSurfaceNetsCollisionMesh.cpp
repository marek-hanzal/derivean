// Cohesive Surface Nets isosurface extractor & Jolt MeshShape builder (405 lines): decodes binary16 SDF volumes and
// extracts cell vertices and quads with bit-identical 1T == NT core::WorkQueue Z-slice parallelism.
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "cache-hints/fn/NonTemporalStreamingCopy.hpp"
#include "concurrency/schema/CacheLineAlignedSlot.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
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

struct CubeEdgeFloatEndpoints {
    float originX = 0.0f;
    float originY = 0.0f;
    float originZ = 0.0f;
    float deltaX = 0.0f;
    float deltaY = 0.0f;
    float deltaZ = 0.0f;
};

consteval std::array<CubeEdgeFloatEndpoints, 12U> buildCubeEdgeFloatEndpoints() noexcept {
    std::array<CubeEdgeFloatEndpoints, 12U> endpoints{};
    for (std::size_t edgeIndex = 0U; edgeIndex < 12U; ++edgeIndex) {
        const auto& firstOffset = cubeCornerOffsets[cubeEdgeCornerPairs[edgeIndex][0U]];
        const auto& secondOffset = cubeCornerOffsets[cubeEdgeCornerPairs[edgeIndex][1U]];
        endpoints[edgeIndex] = CubeEdgeFloatEndpoints{
            .originX = static_cast<float>(firstOffset[0U]),
            .originY = static_cast<float>(firstOffset[1U]),
            .originZ = static_cast<float>(firstOffset[2U]),
            .deltaX = static_cast<float>(secondOffset[0U] - firstOffset[0U]),
            .deltaY = static_cast<float>(secondOffset[1U] - firstOffset[1U]),
            .deltaZ = static_cast<float>(secondOffset[2U] - firstOffset[2U]),
        };
    }
    return endpoints;
}

consteval std::array<std::uint16_t, 256U> buildSurfaceNetsEdgeCrossingMaskTable() noexcept {
    std::array<std::uint16_t, 256U> table{};
    for (std::uint32_t solidMask = 0U; solidMask < 256U; ++solidMask) {
        std::uint16_t activeEdgeMask = 0U;
        for (std::uint32_t edgeIndex = 0U; edgeIndex < 12U; ++edgeIndex) {
            const std::uint32_t firstSolid = (solidMask >> cubeEdgeCornerPairs[edgeIndex][0U]) & 1U;
            const std::uint32_t secondSolid = (solidMask >> cubeEdgeCornerPairs[edgeIndex][1U]) & 1U;
            activeEdgeMask |= static_cast<std::uint16_t>((firstSolid ^ secondSolid) << edgeIndex);
        }
        table[solidMask] = activeEdgeMask;
    }
    return table;
}

constexpr std::array<CubeEdgeFloatEndpoints, 12U> cubeEdgeFloatEndpoints = buildCubeEdgeFloatEndpoints();
constexpr std::array<std::uint16_t, 256U> surfaceNetsEdgeCrossingMaskBySolidMask =
    buildSurfaceNetsEdgeCrossingMaskTable();

[[nodiscard]] inline float readCornerDistance(std::span<const float> decodedDistances, std::uint32_t samplesX,
                                              std::uint32_t samplesY, std::uint32_t indexX, std::uint32_t indexY,
                                              std::uint32_t indexZ) noexcept {
    const std::size_t flatIndex =
        (static_cast<std::size_t>(indexZ) * static_cast<std::size_t>(samplesY) + static_cast<std::size_t>(indexY)) *
            static_cast<std::size_t>(samplesX) +
        static_cast<std::size_t>(indexX);
    return decodedDistances[flatIndex];
}

[[nodiscard]] inline std::size_t computeCellFlatIndex(std::uint32_t cellsX, std::uint32_t cellsY, std::uint32_t cellX,
                                                      std::uint32_t cellY, std::uint32_t cellZ) noexcept {
    return (static_cast<std::size_t>(cellZ) * static_cast<std::size_t>(cellsY) + static_cast<std::size_t>(cellY)) *
               static_cast<std::size_t>(cellsX) +
           static_cast<std::size_t>(cellX);
}

void appendCollisionQuad(const JPH::VertexList& vertices, std::uint32_t indexZero, std::uint32_t indexOne,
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
    const std::uint32_t firstTriangleThirdUnflipped =
        branchlessMath::selectBranchlessUint32(splitZeroTwo, indexTwo, indexThree);
    const std::uint32_t firstTriangleSecond =
        branchlessMath::selectBranchlessUint32(flipWinding, firstTriangleThirdUnflipped, indexOne);
    const std::uint32_t firstTriangleThird =
        branchlessMath::selectBranchlessUint32(flipWinding, indexOne, firstTriangleThirdUnflipped);
    const std::uint32_t secondTriangleFirst = branchlessMath::selectBranchlessUint32(splitZeroTwo, indexZero, indexOne);
    const std::uint32_t secondTriangleSecond =
        branchlessMath::selectBranchlessUint32(flipWinding, indexThree, indexTwo);
    const std::uint32_t secondTriangleThird = branchlessMath::selectBranchlessUint32(flipWinding, indexTwo, indexThree);
    trianglesOut.emplace_back(indexZero, firstTriangleSecond, firstTriangleThird);
    trianglesOut.emplace_back(secondTriangleFirst, secondTriangleSecond, secondTriangleThird);
}

void extractCellVerticesForSlice(std::span<const float> decodedDistances, std::uint32_t samplesX,
                                 std::uint32_t samplesY, std::uint32_t cellsX, std::uint32_t cellsY,
                                 std::uint32_t cellZ, float spacingMeters,
                                 std::vector<std::uint32_t>& cellVertexIndices, JPH::VertexList& sliceVerticesOut) {
    const std::size_t rowStride = static_cast<std::size_t>(samplesX);
    const std::size_t sliceStride = rowStride * static_cast<std::size_t>(samplesY);
    const std::size_t sliceBaseOffset = static_cast<std::size_t>(cellZ) * sliceStride;
    for (std::uint32_t cellY = 0U; cellY < cellsY; ++cellY) {
        const std::size_t rowBaseOffset = sliceBaseOffset + static_cast<std::size_t>(cellY) * rowStride;
        for (std::uint32_t cellX = 0U; cellX < cellsX; ++cellX) {
            const std::size_t corner000Offset = rowBaseOffset + static_cast<std::size_t>(cellX);
            const std::size_t corner010Offset = corner000Offset + rowStride;
            const std::size_t corner001Offset = corner000Offset + sliceStride;
            const std::size_t corner011Offset = corner001Offset + rowStride;
            const std::array<float, 8U> cornerValues{
                decodedDistances[corner000Offset], decodedDistances[corner000Offset + 1U],
                decodedDistances[corner010Offset], decodedDistances[corner010Offset + 1U],
                decodedDistances[corner001Offset], decodedDistances[corner001Offset + 1U],
                decodedDistances[corner011Offset], decodedDistances[corner011Offset + 1U],
            };
            const std::uint32_t solidMask = (static_cast<std::uint32_t>(cornerValues[0U] <= 0.0f) << 0U) |
                                            (static_cast<std::uint32_t>(cornerValues[1U] <= 0.0f) << 1U) |
                                            (static_cast<std::uint32_t>(cornerValues[2U] <= 0.0f) << 2U) |
                                            (static_cast<std::uint32_t>(cornerValues[3U] <= 0.0f) << 3U) |
                                            (static_cast<std::uint32_t>(cornerValues[4U] <= 0.0f) << 4U) |
                                            (static_cast<std::uint32_t>(cornerValues[5U] <= 0.0f) << 5U) |
                                            (static_cast<std::uint32_t>(cornerValues[6U] <= 0.0f) << 6U) |
                                            (static_cast<std::uint32_t>(cornerValues[7U] <= 0.0f) << 7U);
            std::uint32_t activeEdgeMask =
                static_cast<std::uint32_t>(surfaceNetsEdgeCrossingMaskBySolidMask[solidMask]);
            if (activeEdgeMask == 0U) {
                continue;
            }

            float sumLocalX = 0.0f;
            float sumLocalY = 0.0f;
            float sumLocalZ = 0.0f;
            const std::uint32_t crossingCount = static_cast<std::uint32_t>(std::popcount(activeEdgeMask));
            while (activeEdgeMask != 0U) {
                const auto edgeIndex = static_cast<std::uint32_t>(std::countr_zero(activeEdgeMask));
                activeEdgeMask &= (activeEdgeMask - 1U);
                const auto& edge = cubeEdgeCornerPairs[edgeIndex];
                const float firstValue = cornerValues[edge[0U]];
                const float secondValue = cornerValues[edge[1U]];
                const float denominator = firstValue - secondValue;
                const bool safeDenominatorValid = branchlessMath::clearSignBitFloat(denominator) > 1.0e-7f;
                const float safeDenominator =
                    branchlessMath::selectBranchlessFloat(safeDenominatorValid, denominator, 1.0f);
                const float fraction = branchlessMath::selectBranchlessFloat(
                    safeDenominatorValid,
                    branchlessMath::clampBranchlessFloat(firstValue / safeDenominator, 0.0f, 1.0f), 0.5f);
                const CubeEdgeFloatEndpoints& endpoints = cubeEdgeFloatEndpoints[edgeIndex];
                sumLocalX += endpoints.originX + fraction * endpoints.deltaX;
                sumLocalY += endpoints.originY + fraction * endpoints.deltaY;
                sumLocalZ += endpoints.originZ + fraction * endpoints.deltaZ;
            }
            const float inverseCount = 1.0f / static_cast<float>(crossingCount);
            cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, cellX, cellY, cellZ)] =
                static_cast<std::uint32_t>(sliceVerticesOut.size());
            sliceVerticesOut.emplace_back((static_cast<float>(cellX) + sumLocalX * inverseCount) * spacingMeters,
                                          (static_cast<float>(cellY) + sumLocalY * inverseCount) * spacingMeters,
                                          (static_cast<float>(cellZ) + sumLocalZ * inverseCount) * spacingMeters);
        }
    }
}

void emitCollisionQuadsForSlice(std::span<const float> decodedDistances, std::uint32_t samplesX, std::uint32_t samplesY,
                                std::uint32_t cellsX, std::uint32_t cellsY, std::uint32_t gridZ,
                                const JPH::VertexList& vertices, std::span<const std::uint32_t> cellVertexIndices,
                                JPH::IndexedTriangleList& trianglesOut) {
    for (std::uint32_t gridY = 1U; gridY < cellsY; ++gridY) {
        for (std::uint32_t gridX = 1U; gridX < cellsX; ++gridX) {
            const bool centerSolid =
                readCornerDistance(decodedDistances, samplesX, samplesY, gridX, gridY, gridZ) <= 0.0f;

            const bool plusXSolid =
                readCornerDistance(decodedDistances, samplesX, samplesY, gridX + 1U, gridY, gridZ) <= 0.0f;
            if (centerSolid != plusXSolid) {
                appendCollisionQuad(
                    vertices, cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY - 1U, gridZ - 1U)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY, gridZ - 1U)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY, gridZ)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY - 1U, gridZ)], !centerSolid,
                    trianglesOut);
            }

            const bool plusYSolid =
                readCornerDistance(decodedDistances, samplesX, samplesY, gridX, gridY + 1U, gridZ) <= 0.0f;
            if (centerSolid != plusYSolid) {
                appendCollisionQuad(
                    vertices, cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX - 1U, gridY, gridZ - 1U)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX - 1U, gridY, gridZ)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY, gridZ)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY, gridZ - 1U)], !centerSolid,
                    trianglesOut);
            }

            const bool plusZSolid =
                readCornerDistance(decodedDistances, samplesX, samplesY, gridX, gridY, gridZ + 1U) <= 0.0f;
            if (centerSolid != plusZSolid) {
                appendCollisionQuad(
                    vertices, cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX - 1U, gridY - 1U, gridZ)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY - 1U, gridZ)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX, gridY, gridZ)],
                    cellVertexIndices[computeCellFlatIndex(cellsX, cellsY, gridX - 1U, gridY, gridZ)], !centerSolid,
                    trianglesOut);
            }
        }
    }
}

} // namespace

ExtractedCollisionShapeSummary buildSurfaceNetsCollisionShape(const LocalSignedDistanceCollisionField& field,
                                                              core::WorkQueue* workQueue) {
    ExtractedCollisionShapeSummary summary{};
    if (!field.isReady()) {
        return summary;
    }

    const std::uint32_t samplesX = field.samplesX;
    const std::uint32_t samplesY = field.samplesY;
    const std::uint32_t samplesZ = field.samplesZ;
    const std::uint32_t cellsX = samplesX - 1U;
    const std::uint32_t cellsY = samplesY - 1U;
    const std::uint32_t cellsZ = samplesZ - 1U;
    const float spacingMeters = static_cast<float>(field.voxelSpacingMeters);
    const std::size_t sampleCount = field.expectedSampleCount();
    const std::size_t sliceSampleStride = static_cast<std::size_t>(samplesX) * static_cast<std::size_t>(samplesY);
    const std::size_t sliceCellStride = static_cast<std::size_t>(cellsX) * static_cast<std::size_t>(cellsY);
    const std::size_t cellCount = sliceCellStride * static_cast<std::size_t>(cellsZ);
    const bool useParallelQueue = workQueue != nullptr && workQueue->threadCount() > 1U && cellsZ >= 4U;

    std::vector<float> decodedDistances(sampleCount);
    if (useParallelQueue) {
        workQueue->runBatch(samplesZ, [&](std::size_t sliceZ) {
            const std::size_t sliceStart = sliceZ * sliceSampleStride;
            const std::size_t sliceEnd = sliceStart + sliceSampleStride;
            for (std::size_t sampleIndex = sliceStart; sampleIndex < sliceEnd; ++sampleIndex) {
                decodedDistances[sampleIndex] = decodeBinary16ToFloat(field.signedDistanceHalfValues[sampleIndex]);
            }
        });
    } else {
        for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
            decodedDistances[sampleIndex] = decodeBinary16ToFloat(field.signedDistanceHalfValues[sampleIndex]);
        }
    }

    std::vector<std::uint32_t> cellVertexIndices(cellCount, invalidCellVertexIndex);
    JPH::VertexList vertices;
    if (useParallelQueue) {
        // Isolate per-slice JPH::VertexList headers onto separate 128-byte Apple Silicon cache lines and accumulate
        // into a stack-local vector inside each slice to eliminate inner-loop cross-core false sharing.
        std::vector<concurrency::CacheLineAlignedSlot<JPH::VertexList>> sliceVertices(cellsZ);
        workQueue->runBatch(cellsZ, [&](std::size_t sliceZ) {
            JPH::VertexList localSliceVertices;
            extractCellVerticesForSlice(decodedDistances, samplesX, samplesY, cellsX, cellsY,
                                        static_cast<std::uint32_t>(sliceZ), spacingMeters, cellVertexIndices,
                                        localSliceVertices);
            sliceVertices[sliceZ].value = std::move(localSliceVertices);
        });
        std::vector<std::uint32_t> sliceVertexOffsets(cellsZ, 0U);
        std::size_t totalVertices = 0U;
        for (std::uint32_t cellZ = 0U; cellZ < cellsZ; ++cellZ) {
            sliceVertexOffsets[cellZ] = static_cast<std::uint32_t>(totalVertices);
            totalVertices += sliceVertices[cellZ].value.size();
        }
        static_assert(std::is_trivially_copyable_v<JPH::Float3>,
                      "JPH::Float3 must remain trivially copyable for non-temporal staging copies.");
        vertices.resize(totalVertices);
        std::size_t vertexWriteOffset = 0U;
        for (std::uint32_t cellZ = 0U; cellZ < cellsZ; ++cellZ) {
            const auto& sliceList = sliceVertices[cellZ].value;
            if (!sliceList.empty()) {
                cacheHints::copyNonTemporalBytes(vertices.data() + vertexWriteOffset, sliceList.data(),
                                                 sliceList.size() * sizeof(JPH::Float3));
                vertexWriteOffset += sliceList.size();
            }
        }
        workQueue->runBatch(cellsZ, [&](std::size_t sliceZ) {
            const std::uint32_t vertexOffset = sliceVertexOffsets[sliceZ];
            if (vertexOffset == 0U) {
                return;
            }
            const std::size_t sliceStart = sliceZ * sliceCellStride;
            const std::size_t sliceEnd = sliceStart + sliceCellStride;
            for (std::size_t cellIndex = sliceStart; cellIndex < sliceEnd; ++cellIndex) {
                const std::uint32_t existingVertexIndex = cellVertexIndices[cellIndex];
                cellVertexIndices[cellIndex] =
                    existingVertexIndex + branchlessMath::selectBranchlessUint32(
                                              existingVertexIndex != invalidCellVertexIndex, vertexOffset, 0U);
            }
        });
    } else {
        vertices.reserve(4096U);
        for (std::uint32_t cellZ = 0U; cellZ < cellsZ; ++cellZ) {
            extractCellVerticesForSlice(decodedDistances, samplesX, samplesY, cellsX, cellsY, cellZ, spacingMeters,
                                        cellVertexIndices, vertices);
        }
    }

    if (vertices.empty()) {
        return summary;
    }

    JPH::IndexedTriangleList triangles;
    if (useParallelQueue && cellsZ >= 2U) {
        const std::size_t interiorSliceCount = static_cast<std::size_t>(cellsZ - 1U);
        std::vector<concurrency::CacheLineAlignedSlot<JPH::IndexedTriangleList>> sliceTriangles(interiorSliceCount);
        workQueue->runBatch(interiorSliceCount, [&](std::size_t sliceOffset) {
            JPH::IndexedTriangleList localSliceTriangles;
            emitCollisionQuadsForSlice(decodedDistances, samplesX, samplesY, cellsX, cellsY,
                                       static_cast<std::uint32_t>(sliceOffset + 1U), vertices, cellVertexIndices,
                                       localSliceTriangles);
            sliceTriangles[sliceOffset].value = std::move(localSliceTriangles);
        });
        std::size_t totalTriangles = 0U;
        for (const auto& sliceSlot : sliceTriangles) {
            totalTriangles += sliceSlot.value.size();
        }
        static_assert(std::is_trivially_copyable_v<JPH::IndexedTriangle>,
                      "JPH::IndexedTriangle must remain trivially copyable for non-temporal staging copies.");
        triangles.resize(totalTriangles);
        std::size_t triangleWriteOffset = 0U;
        for (const auto& sliceSlot : sliceTriangles) {
            const auto& sliceList = sliceSlot.value;
            if (!sliceList.empty()) {
                cacheHints::copyNonTemporalBytes(triangles.data() + triangleWriteOffset, sliceList.data(),
                                                 sliceList.size() * sizeof(JPH::IndexedTriangle));
                triangleWriteOffset += sliceList.size();
            }
        }
    } else {
        triangles.reserve(vertices.size() * 2U);
        for (std::uint32_t gridZ = 1U; gridZ < cellsZ; ++gridZ) {
            emitCollisionQuadsForSlice(decodedDistances, samplesX, samplesY, cellsX, cellsY, gridZ, vertices,
                                       cellVertexIndices, triangles);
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
