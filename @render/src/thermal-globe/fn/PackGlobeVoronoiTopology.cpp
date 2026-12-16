#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::render::world {

PackedGlobeVoronoiTopology packGlobeVoronoiTopology(const derivean::world::voronoiSphere::VoronoiSphereGrid& grid) {
    PackedGlobeVoronoiTopology packed{};
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t triangleCount = grid.triangles.size();
    const std::size_t hierarchyNodeCount = grid.hierarchyNodes.size();

    packed.cells.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double solidAngle =
            cellIndex < grid.cellSolidAnglesSteradians.size() ? grid.cellSolidAnglesSteradians[cellIndex] : 0.0;
        const double characteristicAngularRadius = solidAngle > 0.0 ? std::sqrt(solidAngle / std::numbers::pi) : 0.0;

        GlobeVoronoiCellRecord record{};
        record.directionAndAngularRadius = glm::vec4{
            static_cast<float>(direction.coordinateX),
            static_cast<float>(direction.coordinateY),
            static_cast<float>(direction.coordinateZ),
            static_cast<float>(characteristicAngularRadius),
        };

        const std::uint32_t neighborCount = std::min<std::uint32_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        record.neighborCellsHighAndCount.z = neighborCount;

        for (std::uint32_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborCellIndex =
                edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            if (slot < 4U) {
                record.neighborCellsLow[static_cast<glm::length_t>(slot)] = neighborCellIndex;
                record.incidentEdgesLow[static_cast<glm::length_t>(slot)] = edgeIndex;
            } else {
                const auto highSlot = static_cast<glm::length_t>(slot - 4U);
                record.neighborCellsHighAndCount[highSlot] = neighborCellIndex;
                record.incidentEdgesHigh[highSlot] = edgeIndex;
            }
        }
        packed.cells[cellIndex] = record;
    }

    packed.triangles.resize(triangleCount);
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& triangle = grid.triangles[triangleIndex];
        packed.triangles[triangleIndex] = GlobeDelaunayTriangleRecord{
            .vertexIndicesAndPadding =
                {
                    triangle.vertexIndices[0],
                    triangle.vertexIndices[1],
                    triangle.vertexIndices[2],
                    0U,
                },
            .neighborTriangleIndicesAndPadding =
                {
                    triangle.neighborTriangleIndices[0],
                    triangle.neighborTriangleIndices[1],
                    triangle.neighborTriangleIndices[2],
                    0U,
                },
        };
    }

    packed.hierarchyNodes.resize(hierarchyNodeCount);
    for (std::size_t nodeIndex = 0U; nodeIndex < hierarchyNodeCount; ++nodeIndex) {
        const auto& node = grid.hierarchyNodes[nodeIndex];
        GlobeHierarchyNodeRecord record{};
        record.centroidAndLeafFlag = glm::vec4{
            static_cast<float>(node.centroidDirection.coordinateX),
            static_cast<float>(node.centroidDirection.coordinateY),
            static_cast<float>(node.centroidDirection.coordinateZ),
            node.isLeafNode ? 1.0f : 0.0f,
        };
        if (node.isLeafNode) {
            record.childOrLeafIndices = {node.leafTriangleIndex, 0U, 0U, 0U};
        } else {
            record.childOrLeafIndices = {
                node.childNodeIndices[0],
                node.childNodeIndices[1],
                node.childNodeIndices[2],
                node.childNodeIndices[3],
            };
        }
        packed.hierarchyNodes[nodeIndex] = record;
    }

    for (std::size_t rootSlot = 0U; rootSlot < grid.rootHierarchyNodeIndices.size(); ++rootSlot) {
        packed.rootHierarchyNodeIndices[rootSlot / 4U][static_cast<glm::length_t>(rootSlot % 4U)] =
            grid.rootHierarchyNodeIndices[rootSlot];
    }
    return packed;
}

std::shared_ptr<const PackedGlobeVoronoiTopology> acquirePackedGlobeVoronoiTopology(
    const std::shared_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid>& grid) {
    if (!grid || grid->totalCellCount == 0U) {
        return nullptr;
    }

    struct CachedTopologyEntry {
        std::weak_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid> grid;
        std::shared_ptr<const PackedGlobeVoronoiTopology> topology;
    };

    static std::mutex cacheMutex;
    static std::vector<CachedTopologyEntry> cacheEntries;
    {
        const std::scoped_lock lock(cacheMutex);
        std::erase_if(cacheEntries, [](const CachedTopologyEntry& entry) noexcept {
            return entry.grid.expired();
        });
        for (const auto& entry : cacheEntries) {
            if (entry.grid.lock() == grid) {
                return entry.topology;
            }
        }
    }

    auto built = std::make_shared<PackedGlobeVoronoiTopology>(packGlobeVoronoiTopology(*grid));
    const std::scoped_lock lock(cacheMutex);
    for (const auto& entry : cacheEntries) {
        if (entry.grid.lock() == grid) {
            return entry.topology;
        }
    }
    cacheEntries.push_back(CachedTopologyEntry{grid, built});
    return built;
}

} // namespace derivean::render::world
