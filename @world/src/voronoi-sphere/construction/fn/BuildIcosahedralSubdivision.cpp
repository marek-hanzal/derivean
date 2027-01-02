#include "voronoi-sphere/construction/fn/BuildIcosahedralSubdivision.hpp"

#include "vector/fn/SphericalGeometry.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/construction/fn/ParallelChunkDispatch.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::world::voronoiSphere {

namespace {

constexpr std::size_t subdivisionParallelChunkSize = 4096U;

// Every vertex in a geodesic icosahedral subdivision has degree 5 (12 base vertices) or 6 (all others),
// so at most 6 incident edges can share the same minimum endpoint vertex index.
struct VertexMidpointBucket {
    std::array<std::uint32_t, 6> partnerVertexIndices{};
    std::array<std::uint32_t, 6> midpointVertexIndices{};
    std::uint8_t entryCount = 0U;
};

void buildBaseIcosahedron(std::vector<core::Vector3Double>& verticesOut,
                          std::vector<std::array<std::uint32_t, 3>>& trianglesOut) {
    const double goldenRatio = 0.5 * (1.0 + std::sqrt(5.0));
    const std::array<core::Vector3Double, 12> rawVertices = {{
        {-1.0, goldenRatio, 0.0},
        {1.0, goldenRatio, 0.0},
        {-1.0, -goldenRatio, 0.0},
        {1.0, -goldenRatio, 0.0},
        {0.0, -1.0, goldenRatio},
        {0.0, 1.0, goldenRatio},
        {0.0, -1.0, -goldenRatio},
        {0.0, 1.0, -goldenRatio},
        {goldenRatio, 0.0, -1.0},
        {goldenRatio, 0.0, 1.0},
        {-goldenRatio, 0.0, -1.0},
        {-goldenRatio, 0.0, 1.0},
    }};

    verticesOut.clear();
    for (const core::Vector3Double& vertex : rawVertices) {
        verticesOut.push_back(normalizeVector(vertex));
    }

    constexpr std::array<std::array<std::uint32_t, 3>, 20> rawFaces = {{
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1},
    }};

    trianglesOut.clear();
    trianglesOut.reserve(20U);
    for (std::array<std::uint32_t, 3> face : rawFaces) {
        const core::Vector3Double& vertex0 = verticesOut[face[0]];
        const core::Vector3Double& vertex1 = verticesOut[face[1]];
        const core::Vector3Double& vertex2 = verticesOut[face[2]];
        const core::Vector3Double normal =
            computeCrossProduct(subtractVectors(vertex1, vertex0), subtractVectors(vertex2, vertex0));
        if (computeDotProduct(normal, vertex0) < 0.0) {
            std::swap(face[1], face[2]);
        }
        trianglesOut.push_back(face);
    }
}

} // namespace

void buildIcosahedralSubdivision(VoronoiSphereGrid& grid, std::uint32_t refinementPasses, core::WorkQueue* workQueue) {
    std::vector<core::Vector3Double> vertices;
    vertices.reserve(computeIcosahedralCellCount(refinementPasses));
    std::vector<std::array<std::uint32_t, 3>> currentLevelTriangles;
    buildBaseIcosahedron(vertices, currentLevelTriangles);

    // Exact geometric sum of hierarchy tree nodes across levels 0..refinementPasses: 20 * (4^(L+1) - 1) / 3.
    const std::size_t exactHierarchyNodeCount = (20ULL * ((1ULL << (2U * (refinementPasses + 1U))) - 1ULL)) / 3ULL;
    grid.hierarchyNodes.reserve(exactHierarchyNodeCount);
    std::vector<std::uint32_t> currentLevelNodeIndices;
    currentLevelNodeIndices.reserve(20U);
    for (std::uint32_t rootIndex = 0; rootIndex < 20U; ++rootIndex) {
        const std::uint32_t nodeIndex = static_cast<std::uint32_t>(grid.hierarchyNodes.size());
        grid.hierarchyNodes.push_back(TriangleHierarchyNode{});
        grid.rootHierarchyNodeIndices[rootIndex] = nodeIndex;
        currentLevelNodeIndices.push_back(nodeIndex);
    }

    for (std::uint32_t passIndex = 0; passIndex < refinementPasses; ++passIndex) {
        std::vector<VertexMidpointBucket> edgeMidpointBuckets(vertices.size());

        auto getOrCreateMidpointVertex = [&](std::uint32_t firstVertex, std::uint32_t secondVertex) -> std::uint32_t {
            const std::uint32_t minimumVertex = std::min(firstVertex, secondVertex);
            const std::uint32_t maximumVertex = std::max(firstVertex, secondVertex);
            VertexMidpointBucket& bucket = edgeMidpointBuckets[minimumVertex];
            for (std::uint8_t slot = 0U; slot < bucket.entryCount; ++slot) {
                if (bucket.partnerVertexIndices[slot] == maximumVertex) {
                    return bucket.midpointVertexIndices[slot];
                }
            }
            const core::Vector3Double midpointDirection =
                normalizeVector(addVectors(vertices[firstVertex], vertices[secondVertex]));
            const std::uint32_t midpointIndex = static_cast<std::uint32_t>(vertices.size());
            vertices.push_back(midpointDirection);
            if (bucket.entryCount < 6U) {
                bucket.partnerVertexIndices[bucket.entryCount] = maximumVertex;
                bucket.midpointVertexIndices[bucket.entryCount] = midpointIndex;
                ++bucket.entryCount;
            }
            return midpointIndex;
        };

        std::vector<std::array<std::uint32_t, 3>> nextLevelTriangles;
        nextLevelTriangles.reserve(currentLevelTriangles.size() * 4U);
        std::vector<std::uint32_t> nextLevelNodeIndices;
        nextLevelNodeIndices.reserve(currentLevelTriangles.size() * 4U);

        for (std::size_t triangleSlot = 0; triangleSlot < currentLevelTriangles.size(); ++triangleSlot) {
            const auto [vertex0, vertex1, vertex2] = currentLevelTriangles[triangleSlot];
            const std::uint32_t midpoint01 = getOrCreateMidpointVertex(vertex0, vertex1);
            const std::uint32_t midpoint12 = getOrCreateMidpointVertex(vertex1, vertex2);
            const std::uint32_t midpoint20 = getOrCreateMidpointVertex(vertex2, vertex0);

            const std::array<std::array<std::uint32_t, 3>, 4> children = {{
                {vertex0, midpoint01, midpoint20},
                {midpoint01, vertex1, midpoint12},
                {midpoint20, midpoint12, vertex2},
                {midpoint01, midpoint12, midpoint20},
            }};

            const std::uint32_t parentNodeIndex = currentLevelNodeIndices[triangleSlot];
            for (std::uint32_t childSlot = 0; childSlot < 4U; ++childSlot) {
                const std::uint32_t childNodeIndex = static_cast<std::uint32_t>(grid.hierarchyNodes.size());
                grid.hierarchyNodes.push_back(TriangleHierarchyNode{});
                grid.hierarchyNodes[parentNodeIndex].childNodeIndices[childSlot] = childNodeIndex;
                nextLevelTriangles.push_back(children[childSlot]);
                nextLevelNodeIndices.push_back(childNodeIndex);
            }
        }

        currentLevelTriangles.swap(nextLevelTriangles);
        currentLevelNodeIndices.swap(nextLevelNodeIndices);
    }

    grid.totalCellCount = static_cast<std::uint32_t>(vertices.size());
    grid.cellDirections = std::move(vertices);

    const std::uint32_t triangleCount = static_cast<std::uint32_t>(currentLevelTriangles.size());
    grid.triangles.resize(triangleCount);
    runParallelIndexChunks(
        workQueue, triangleCount, subdivisionParallelChunkSize, [&](std::size_t beginIndex, std::size_t endIndex) {
            for (std::size_t triangleSlot = beginIndex; triangleSlot < endIndex; ++triangleSlot) {
                const auto triangleIndex = static_cast<std::uint32_t>(triangleSlot);
                DelaunayTriangle& triangle = grid.triangles[triangleIndex];
                triangle.vertexIndices = currentLevelTriangles[triangleIndex];
                triangle.circumcenterDirection = computeSphericalCircumcenter(
                    grid.cellDirections[triangle.vertexIndices[0]], grid.cellDirections[triangle.vertexIndices[1]],
                    grid.cellDirections[triangle.vertexIndices[2]]);
                triangle.centroidDirection =
                    normalizeVector(addVectors(addVectors(grid.cellDirections[triangle.vertexIndices[0]],
                                                          grid.cellDirections[triangle.vertexIndices[1]]),
                                               grid.cellDirections[triangle.vertexIndices[2]]));

                TriangleHierarchyNode& leafNode = grid.hierarchyNodes[currentLevelNodeIndices[triangleIndex]];
                leafNode.isLeafNode = true;
                leafNode.leafTriangleIndex = triangleIndex;
            }
        });
}

} // namespace derivean::world::voronoiSphere
