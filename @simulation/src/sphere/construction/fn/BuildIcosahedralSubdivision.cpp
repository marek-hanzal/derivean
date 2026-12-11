#include "sphere/construction/fn/BuildIcosahedralSubdivision.hpp"

#include "geometry/fn/SphericalGeometry.hpp"
#include "sphere/construction/fn/OrderedVertexPairKey.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::simulation::sphere {

namespace {

void buildBaseIcosahedron(std::vector<math::Vector3Double>& verticesOut,
                          std::vector<std::array<std::uint32_t, 3>>& trianglesOut) {
    const double goldenRatio = 0.5 * (1.0 + std::sqrt(5.0));
    const std::array<math::Vector3Double, 12> rawVertices = {{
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
    verticesOut.reserve(12U);
    for (const math::Vector3Double& vertex : rawVertices) {
        verticesOut.push_back(math::normalizeVector(vertex));
    }

    constexpr std::array<std::array<std::uint32_t, 3>, 20> rawFaces = {{
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1},
    }};

    trianglesOut.clear();
    trianglesOut.reserve(20U);
    for (std::array<std::uint32_t, 3> face : rawFaces) {
        // Guarantee strict outward CCW winding on every base face.
        const math::Vector3Double& vertex0 = verticesOut[face[0]];
        const math::Vector3Double& vertex1 = verticesOut[face[1]];
        const math::Vector3Double& vertex2 = verticesOut[face[2]];
        const math::Vector3Double normal =
            math::computeCrossProduct(math::subtractVectors(vertex1, vertex0), math::subtractVectors(vertex2, vertex0));
        if (math::computeDotProduct(normal, vertex0) < 0.0) {
            std::swap(face[1], face[2]);
        }
        trianglesOut.push_back(face);
    }
}

} // namespace

void buildIcosahedralSubdivision(VoronoiSphereGrid& grid, std::uint32_t refinementPasses) {
    std::vector<math::Vector3Double> vertices;
    std::vector<std::array<std::uint32_t, 3>> currentLevelTriangles;
    buildBaseIcosahedron(vertices, currentLevelTriangles);

    // Build hierarchical subdivision tree simultaneously so point location runs in O(log(cellCount)).
    // Exact geometric sum of tree nodes across levels 0..refinementPasses: 20 * (4^(L+1) - 1) / 3.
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
        std::unordered_map<std::uint64_t, std::uint32_t> edgeMidpointCache;
        edgeMidpointCache.reserve(currentLevelTriangles.size() * 2U);

        auto getOrCreateMidpointVertex = [&](std::uint32_t firstVertex, std::uint32_t secondVertex) -> std::uint32_t {
            const std::uint64_t key = makeOrderedVertexPairKey(firstVertex, secondVertex);
            const auto foundIterator = edgeMidpointCache.find(key);
            if (foundIterator != edgeMidpointCache.end()) {
                return foundIterator->second;
            }
            const math::Vector3Double midpointDirection =
                math::normalizeVector(math::addVectors(vertices[firstVertex], vertices[secondVertex]));
            const std::uint32_t midpointIndex = static_cast<std::uint32_t>(vertices.size());
            vertices.push_back(midpointDirection);
            edgeMidpointCache.emplace(key, midpointIndex);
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

    // Populate leaf Delaunay triangles and link hierarchy leaves.
    const std::uint32_t triangleCount = static_cast<std::uint32_t>(currentLevelTriangles.size());
    grid.triangles.resize(triangleCount);
    for (std::uint32_t triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
        DelaunayTriangle& triangle = grid.triangles[triangleIndex];
        triangle.vertexIndices = currentLevelTriangles[triangleIndex];
        triangle.circumcenterDirection = computeSphericalCircumcenter(grid.cellDirections[triangle.vertexIndices[0]],
                                                                      grid.cellDirections[triangle.vertexIndices[1]],
                                                                      grid.cellDirections[triangle.vertexIndices[2]]);
        triangle.centroidDirection =
            math::normalizeVector(math::addVectors(math::addVectors(grid.cellDirections[triangle.vertexIndices[0]],
                                                                    grid.cellDirections[triangle.vertexIndices[1]]),
                                                   grid.cellDirections[triangle.vertexIndices[2]]));

        TriangleHierarchyNode& leafNode = grid.hierarchyNodes[currentLevelNodeIndices[triangleIndex]];
        leafNode.isLeafNode = true;
        leafNode.leafTriangleIndex = triangleIndex;
    }
}

} // namespace derivean::simulation::sphere
