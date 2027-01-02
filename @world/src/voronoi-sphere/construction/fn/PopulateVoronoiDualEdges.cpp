#include "voronoi-sphere/construction/fn/PopulateVoronoiDualEdges.hpp"

#include "vector/fn/SphericalGeometry.hpp"
#include "voronoi-sphere/construction/fn/ParallelChunkDispatch.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::world::voronoiSphere {

namespace {

constexpr std::size_t edgeGeometryParallelChunkSize = 4096U;

// Every cell has degree 5 or 6, so storing dual edges under firstCellIndex = min(vertexA, vertexB)
// eliminates per-edge heap hash-map nodes and avoids sorting the full 160-byte VoronoiSphereEdge array.
struct CellEdgeRecord {
    std::uint32_t secondCellIndex = 0U;
    std::uint32_t firstTriangleAndEdgeSlot = 0U;
    std::uint32_t secondTriangleIndex = 0U;
};

struct CellEdgeBucket {
    std::array<CellEdgeRecord, 6> records{};
    std::uint8_t entryCount = 0U;
};

} // namespace

void populateVoronoiDualEdges(VoronoiSphereGrid& grid, core::WorkQueue* workQueue) {
    const auto triangleCount = static_cast<std::uint32_t>(grid.triangles.size());
    const double planetRadiusMeters = grid.planetRadiusMeters;
    const std::size_t cellChunkCount =
        (static_cast<std::size_t>(grid.totalCellCount) + edgeGeometryParallelChunkSize - 1U) /
        edgeGeometryParallelChunkSize;

    {
        std::vector<CellEdgeBucket> edgeBuckets(grid.totalCellCount);
        std::vector<std::uint8_t> neighborFillCounts(grid.totalCellCount, 0U);

        for (std::uint32_t triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
            const auto& triangleVertices = grid.triangles[triangleIndex].vertexIndices;
            for (std::uint32_t edgeSlot = 0; edgeSlot < 3U; ++edgeSlot) {
                const std::uint32_t vertexA = triangleVertices[edgeSlot];
                const std::uint32_t vertexB = triangleVertices[(edgeSlot + 1U) % 3U];
                const std::uint32_t firstCellIndex = std::min(vertexA, vertexB);
                const std::uint32_t secondCellIndex = std::max(vertexA, vertexB);
                CellEdgeBucket& bucket = edgeBuckets[firstCellIndex];

                std::uint8_t matchedSlot = bucket.entryCount;
                for (std::uint8_t slot = 0U; slot < bucket.entryCount; ++slot) {
                    if (bucket.records[slot].secondCellIndex == secondCellIndex) {
                        matchedSlot = slot;
                        break;
                    }
                }

                if (matchedSlot == bucket.entryCount) {
                    if (bucket.entryCount < 6U) {
                        bucket.records[bucket.entryCount] = CellEdgeRecord{
                            .secondCellIndex = secondCellIndex,
                            .firstTriangleAndEdgeSlot = (triangleIndex << 2U) | edgeSlot,
                            .secondTriangleIndex = triangleIndex,
                        };
                        ++bucket.entryCount;
                    }
                } else {
                    CellEdgeRecord& record = bucket.records[matchedSlot];
                    const std::uint32_t partnerTriangleIndex = record.firstTriangleAndEdgeSlot >> 2U;
                    const std::uint32_t partnerEdgeSlot = record.firstTriangleAndEdgeSlot & 3U;
                    record.secondTriangleIndex = triangleIndex;

                    grid.triangles[triangleIndex].neighborTriangleIndices[edgeSlot] = partnerTriangleIndex;
                    grid.triangles[partnerTriangleIndex].neighborTriangleIndices[partnerEdgeSlot] = triangleIndex;

                    if (neighborFillCounts[firstCellIndex] < 6U) {
                        grid.cellNeighborIndices[firstCellIndex][neighborFillCounts[firstCellIndex]++] =
                            secondCellIndex;
                    }
                    if (neighborFillCounts[secondCellIndex] < 6U) {
                        grid.cellNeighborIndices[secondCellIndex][neighborFillCounts[secondCellIndex]++] =
                            firstCellIndex;
                    }
                }
            }
        }

        std::vector<std::uint32_t> cellEdgeOffsets(static_cast<std::size_t>(grid.totalCellCount) + 1U, 0U);
        for (std::uint32_t firstCellIndex = 0U; firstCellIndex < grid.totalCellCount; ++firstCellIndex) {
            CellEdgeBucket& bucket = edgeBuckets[firstCellIndex];
            for (std::uint8_t slot = 1U; slot < bucket.entryCount; ++slot) {
                const CellEdgeRecord keyRecord = bucket.records[slot];
                std::uint8_t insertSlot = slot;
                while (insertSlot > 0U && bucket.records[insertSlot - 1U].secondCellIndex > keyRecord.secondCellIndex) {
                    bucket.records[insertSlot] = bucket.records[insertSlot - 1U];
                    --insertSlot;
                }
                bucket.records[insertSlot] = keyRecord;
            }
            cellEdgeOffsets[static_cast<std::size_t>(firstCellIndex) + 1U] =
                cellEdgeOffsets[firstCellIndex] + bucket.entryCount;
        }

        grid.edges.resize(cellEdgeOffsets[grid.totalCellCount]);
        std::vector<double> chunkMinimumCellWidths(std::max<std::size_t>(cellChunkCount, 1U),
                                                   std::numeric_limits<double>::max());

        runParallelIndexChunks(
            workQueue, grid.totalCellCount, edgeGeometryParallelChunkSize,
            [&](std::size_t beginIndex, std::size_t endIndex) {
                double localMinimumCellWidth = std::numeric_limits<double>::max();
                for (std::size_t cellSlot = beginIndex; cellSlot < endIndex; ++cellSlot) {
                    const auto firstCellIndex = static_cast<std::uint32_t>(cellSlot);
                    const CellEdgeBucket& bucket = edgeBuckets[firstCellIndex];
                    const std::uint32_t baseEdgeIndex = cellEdgeOffsets[firstCellIndex];
                    const core::Vector3Double& firstDirection = grid.cellDirections[firstCellIndex];

                    for (std::uint8_t slot = 0U; slot < bucket.entryCount; ++slot) {
                        const CellEdgeRecord& record = bucket.records[slot];
                        const std::uint32_t secondCellIndex = record.secondCellIndex;
                        const std::uint32_t partnerTriangleIndex = record.firstTriangleAndEdgeSlot >> 2U;
                        const core::Vector3Double& secondDirection = grid.cellDirections[secondCellIndex];
                        const core::Vector3Double& voronoiStart =
                            grid.triangles[partnerTriangleIndex].circumcenterDirection;
                        const core::Vector3Double& voronoiEnd =
                            grid.triangles[record.secondTriangleIndex].circumcenterDirection;

                        const double voronoiEdgeArcRadians = computeGreatCircleArcRadians(voronoiStart, voronoiEnd);
                        const double centerArcRadians = computeGreatCircleArcRadians(firstDirection, secondDirection);
                        const double voronoiEdgeLengthMeters = voronoiEdgeArcRadians * planetRadiusMeters;
                        const double centerDistanceMeters = centerArcRadians * planetRadiusMeters;
                        localMinimumCellWidth = std::min(localMinimumCellWidth, centerDistanceMeters);

                        const core::Vector3Double outwardTangentFromFirst = normalizeVector(
                            projectOntoTangentPlane(subtractVectors(secondDirection, firstDirection), firstDirection));
                        const core::Vector3Double outwardTangentFromSecond = normalizeVector(
                            projectOntoTangentPlane(subtractVectors(firstDirection, secondDirection), secondDirection));
                        const core::Vector3Double midpointDirection =
                            normalizeVector(addVectors(voronoiStart, voronoiEnd));

                        grid.edges[baseEdgeIndex + slot] = VoronoiSphereEdge{
                            firstCellIndex,
                            secondCellIndex,
                            voronoiEdgeArcRadians,
                            centerArcRadians,
                            voronoiEdgeLengthMeters,
                            centerDistanceMeters,
                            outwardTangentFromFirst,
                            outwardTangentFromSecond,
                            voronoiStart,
                            voronoiEnd,
                            midpointDirection,
                        };
                    }
                }
                chunkMinimumCellWidths[beginIndex / edgeGeometryParallelChunkSize] = localMinimumCellWidth;
            });

        for (const double chunkMinimumWidth : chunkMinimumCellWidths) {
            grid.minimumCellWidthMeters = std::min(grid.minimumCellWidthMeters, chunkMinimumWidth);
        }
    }

    grid.cellIncidentEdgeIndices.assign(grid.totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});
    grid.cellIncidentEdgeSigns.assign(grid.totalCellCount, std::array<std::int8_t, 6>{0, 0, 0, 0, 0, 0});
    std::vector<std::uint8_t> incidentEdgeFillCounts(grid.totalCellCount, 0U);
    for (std::uint32_t edgeIndex = 0; edgeIndex < static_cast<std::uint32_t>(grid.edges.size()); ++edgeIndex) {
        const VoronoiSphereEdge& edge = grid.edges[edgeIndex];
        const std::uint8_t firstSlot = incidentEdgeFillCounts[edge.firstCellIndex]++;
        if (firstSlot < 6U) {
            grid.cellIncidentEdgeIndices[edge.firstCellIndex][firstSlot] = edgeIndex;
            grid.cellIncidentEdgeSigns[edge.firstCellIndex][firstSlot] = 1;
        }
        const std::uint8_t secondSlot = incidentEdgeFillCounts[edge.secondCellIndex]++;
        if (secondSlot < 6U) {
            grid.cellIncidentEdgeIndices[edge.secondCellIndex][secondSlot] = edgeIndex;
            grid.cellIncidentEdgeSigns[edge.secondCellIndex][secondSlot] = -1;
        }
    }
}

} // namespace derivean::world::voronoiSphere
