// Cohesive Spherical Centroidal Voronoi Tessellation (SCVT) generator, Lloyd relaxation,
// dual Delaunay adjacency/hierarchy builder, thread-safe memoization cache, and exact barycentric locator (795 lines).
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <mutex>
#include <numbers>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::simulation::sphere {

namespace {

inline std::uint32_t expandBits10To30(std::uint32_t value) noexcept {
    value = (value | (value << 16U)) & 0x030000FFU;
    value = (value | (value << 8U)) & 0x0300F00FU;
    value = (value | (value << 4U)) & 0x030C30C3U;
    value = (value | (value << 2U)) & 0x09249249U;
    return value;
}

inline std::uint32_t computeUnitDirectionMortonCode(const math::Vector3Double& unitDirection) noexcept {
    const auto quantizeCoordinate = [](double coordinate) noexcept -> std::uint32_t {
        const double normalized = std::clamp((coordinate + 1.0) * 0.5, 0.0, 1.0);
        return static_cast<std::uint32_t>(normalized * 1023.0);
    };
    const std::uint32_t quantizedX = quantizeCoordinate(unitDirection.coordinateX);
    const std::uint32_t quantizedY = quantizeCoordinate(unitDirection.coordinateY);
    const std::uint32_t quantizedZ = quantizeCoordinate(unitDirection.coordinateZ);
    return (expandBits10To30(quantizedX) << 2U) | (expandBits10To30(quantizedY) << 1U) | expandBits10To30(quantizedZ);
}

inline std::uint64_t makeOrderedVertexPairKey(std::uint32_t firstVertex, std::uint32_t secondVertex) noexcept {
    const std::uint32_t lowVertex = std::min(firstVertex, secondVertex);
    const std::uint32_t highVertex = std::max(firstVertex, secondVertex);
    return (static_cast<std::uint64_t>(lowVertex) << 32U) | static_cast<std::uint64_t>(highVertex);
}

// Exact spherical triangle solid angle via Van Oosterom & Strackee (1983) / Girard spherical excess.
inline double computeSphericalTriangleSolidAngle(
    const math::Vector3Double& vertexA,
    const math::Vector3Double& vertexB,
    const math::Vector3Double& vertexC
) noexcept {
    const double numerator = std::abs(math::computeDotProduct(vertexA, math::computeCrossProduct(vertexB, vertexC)));
    const double denominator = 1.0 +
        math::computeDotProduct(vertexA, vertexB) +
        math::computeDotProduct(vertexB, vertexC) +
        math::computeDotProduct(vertexC, vertexA);
    return 2.0 * std::atan2(numerator, denominator);
}

inline double computeGreatCircleArcLengthMeters(
    const math::Vector3Double& firstDirection,
    const math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept {
    const double cosineAngle = std::clamp(math::computeDotProduct(firstDirection, secondDirection), -1.0, 1.0);
    return std::acos(cosineAngle) * planetRadiusMeters;
}

inline math::Vector3Double computeSphericalCircumcenter(
    const math::Vector3Double& vertex0,
    const math::Vector3Double& vertex1,
    const math::Vector3Double& vertex2
) noexcept {
    const math::Vector3Double edge01 = math::subtractVectors(vertex1, vertex0);
    const math::Vector3Double edge02 = math::subtractVectors(vertex2, vertex0);
    return math::normalizeVector(math::computeCrossProduct(edge01, edge02));
}

void computeLocalEastNorthTangents(
    const math::Vector3Double& unitNormal,
    math::Vector3Double& eastTangentOut,
    math::Vector3Double& northTangentOut
) noexcept {
    const math::Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    math::Vector3Double eastCandidate = math::computeCrossProduct(northPoleAxis, unitNormal);
    if (math::computeVectorLengthSquared(eastCandidate) < 1.0e-12) {
        const math::Vector3Double fallbackAxis{0.0, 0.0, 1.0};
        eastCandidate = math::computeCrossProduct(fallbackAxis, unitNormal);
    }
    eastTangentOut = math::normalizeVector(eastCandidate);
    northTangentOut = math::normalizeVector(math::computeCrossProduct(unitNormal, eastTangentOut));
}

void buildBaseIcosahedron(
    std::vector<math::Vector3Double>& verticesOut,
    std::vector<std::array<std::uint32_t, 3>>& trianglesOut
) {
    const double goldenRatio = 0.5 * (1.0 + std::sqrt(5.0));
    const std::array<math::Vector3Double, 12> rawVertices = {{
        {-1.0,  goldenRatio,  0.0},
        { 1.0,  goldenRatio,  0.0},
        {-1.0, -goldenRatio,  0.0},
        { 1.0, -goldenRatio,  0.0},
        { 0.0, -1.0,  goldenRatio},
        { 0.0,  1.0,  goldenRatio},
        { 0.0, -1.0, -goldenRatio},
        { 0.0,  1.0, -goldenRatio},
        { goldenRatio,  0.0, -1.0},
        { goldenRatio,  0.0,  1.0},
        {-goldenRatio,  0.0, -1.0},
        {-goldenRatio,  0.0,  1.0},
    }};

    verticesOut.clear();
    verticesOut.reserve(12U);
    for (const math::Vector3Double& vertex : rawVertices) {
        verticesOut.push_back(math::normalizeVector(vertex));
    }

    constexpr std::array<std::array<std::uint32_t, 3>, 20> rawFaces = {{
        {0, 11, 5},  {0, 5, 1},   {0, 1, 7},   {0, 7, 10},  {0, 10, 11},
        {1, 5, 9},   {5, 11, 4},  {11, 10, 2}, {10, 7, 6},  {7, 1, 8},
        {3, 9, 4},   {3, 4, 2},   {3, 2, 6},   {3, 6, 8},   {3, 8, 9},
        {4, 9, 5},   {2, 4, 11},  {6, 2, 10},  {8, 6, 7},   {9, 8, 1},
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

void buildOrderedCellIncidentTriangles(
    std::uint32_t totalCellCount,
    const std::vector<math::Vector3Double>& cellDirections,
    const std::vector<DelaunayTriangle>& triangles,
    std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTrianglesOut,
    std::vector<std::uint8_t>& incidentCountsOut
) {
    orderedIncidentTrianglesOut.assign(totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});
    incidentCountsOut.assign(totalCellCount, 0U);

    for (std::uint32_t triangleIndex = 0; triangleIndex < static_cast<std::uint32_t>(triangles.size()); ++triangleIndex) {
        const auto& vertices = triangles[triangleIndex].vertexIndices;
        for (std::uint32_t cornerSlot = 0; cornerSlot < 3U; ++cornerSlot) {
            const std::uint32_t cellIndex = vertices[cornerSlot];
            const std::uint8_t slot = incidentCountsOut[cellIndex];
            if (slot < 6U) {
                orderedIncidentTrianglesOut[cellIndex][slot] = triangleIndex;
                incidentCountsOut[cellIndex] = static_cast<std::uint8_t>(slot + 1U);
            }
        }
    }

    // Sort incident triangles strictly CCW around each cell generator direction.
    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const std::uint8_t count = incidentCountsOut[cellIndex];
        const math::Vector3Double& cellDirection = cellDirections[cellIndex];
        math::Vector3Double eastTangent{};
        math::Vector3Double northTangent{};
        computeLocalEastNorthTangents(cellDirection, eastTangent, northTangent);

        std::array<std::pair<double, std::uint32_t>, 6> anglePairs{};
        for (std::uint8_t slot = 0; slot < count; ++slot) {
            const std::uint32_t triangleIndex = orderedIncidentTrianglesOut[cellIndex][slot];
            const math::Vector3Double offset =
                math::subtractVectors(triangles[triangleIndex].circumcenterDirection, cellDirection);
            const double coordinateEast = math::computeDotProduct(offset, eastTangent);
            const double coordinateNorth = math::computeDotProduct(offset, northTangent);
            anglePairs[slot] = {std::atan2(coordinateNorth, coordinateEast), triangleIndex};
        }
        std::sort(
            anglePairs.begin(),
            anglePairs.begin() + count,
            [](const auto& firstPair, const auto& secondPair) { return firstPair.first < secondPair.first; }
        );
        for (std::uint8_t slot = 0; slot < count; ++slot) {
            orderedIncidentTrianglesOut[cellIndex][slot] = anglePairs[slot].second;
        }
    }
}

void refreshHierarchyCentroidsBottomUp(
    VoronoiSphereGrid& grid,
    std::uint32_t nodeIndex
) noexcept {
    TriangleHierarchyNode& node = grid.hierarchyNodes[nodeIndex];
    if (node.isLeafNode) {
        node.centroidDirection = grid.triangles[node.leafTriangleIndex].centroidDirection;
        return;
    }
    math::Vector3Double accumulatedCentroid{0.0, 0.0, 0.0};
    for (std::uint32_t childSlot = 0; childSlot < 4U; ++childSlot) {
        const std::uint32_t childIndex = node.childNodeIndices[childSlot];
        refreshHierarchyCentroidsBottomUp(grid, childIndex);
        accumulatedCentroid = math::addVectors(accumulatedCentroid, grid.hierarchyNodes[childIndex].centroidDirection);
    }
    node.centroidDirection = math::normalizeVector(accumulatedCentroid);
}

} // namespace

void computeGeographicEastNorthTangents(
    const math::Vector3Double& unitNormal,
    math::Vector3Double& eastTangent,
    math::Vector3Double& northTangent
) noexcept {
    const double horizontalLength = std::hypot(unitNormal.coordinateX, unitNormal.coordinateZ);
    if (horizontalLength == 0.0) {
        computeLocalEastNorthTangents(unitNormal, eastTangent, northTangent);
        return;
    }
    eastTangent = {unitNormal.coordinateZ / horizontalLength, 0.0, -unitNormal.coordinateX / horizontalLength};
    northTangent = math::normalizeVector(math::computeCrossProduct(unitNormal, eastTangent));
}

GeographicCoordinatesDegrees computeGeographicCoordinatesDegrees(
    const math::Vector3Double& unitDirection
) noexcept {
    constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
    const double clampedY = std::clamp(unitDirection.coordinateY, -1.0, 1.0);
    const double latitudeDegrees = std::asin(clampedY) * radiansToDegrees;
    // East-positive ECEF convention matching local ENU (east = cross(+Y, up)) and the orbital flat map:
    // +X is 0 deg, -Z is +90 deg East, +Z is -90 deg (90 deg West), and -X is +/-180 deg.
    const double eastSineComponent = (unitDirection.coordinateZ == 0.0) ? 0.0 : -unitDirection.coordinateZ;
    double longitudeDegrees = std::atan2(eastSineComponent, unitDirection.coordinateX) * radiansToDegrees;
    if (longitudeDegrees == 0.0) {
        longitudeDegrees = 0.0;
    }
    return GeographicCoordinatesDegrees{latitudeDegrees, longitudeDegrees};
}

math::Vector3Double computeDirectionFromGeographicDegrees(
    double latitudeDegrees,
    double longitudeDegrees
) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    const double latitudeRadians = latitudeDegrees * degreesToRadians;
    const double longitudeRadians = longitudeDegrees * degreesToRadians;
    const double cosineLatitude = std::cos(latitudeRadians);
    // Avoid producing IEEE-754 -0.0 when longitude is an integer multiple of 180 deg at the prime meridian.
    const double coordinateZ = 0.0 - cosineLatitude * std::sin(longitudeRadians);
    return math::Vector3Double{
        cosineLatitude * std::cos(longitudeRadians),
        std::sin(latitudeRadians),
        coordinateZ,
    };
}

namespace {

std::uint32_t resolveGeodesicRefinementPasses(double targetCellSpacingKilometers, double planetRadiusMeters) noexcept {
    // Base icosahedron edge arc length on a sphere of radius R is ~1.10715 * R (~7,054 km for Earth).
    // Each geodesic bisection halves the cell spacing cleanly.
    const double baseEdgeKilometers = 1.1071487177940905 * (planetRadiusMeters * 1.0e-3);
    const double safeTargetKilometers = std::clamp(targetCellSpacingKilometers, 40.0, baseEdgeKilometers);
    const double exactPasses = std::log2(baseEdgeKilometers / safeTargetKilometers);
    return static_cast<std::uint32_t>(std::clamp(std::round(exactPasses), 1.0, 7.0));
}

struct VoronoiGridCacheKey {
    std::uint64_t spacingBits = 0ULL;
    std::uint64_t radiusBits = 0ULL;
    std::uint32_t lloydIterations = 0U;

    bool operator==(const VoronoiGridCacheKey& other) const noexcept = default;
};

struct VoronoiGridCacheKeyHash {
    std::size_t operator()(const VoronoiGridCacheKey& key) const noexcept {
        std::size_t hashValue = std::hash<std::uint64_t>{}(key.spacingBits);
        hashValue ^= std::hash<std::uint64_t>{}(key.radiusBits) + 0x9E3779B97F4A7C15ULL + (hashValue << 6U) + (hashValue >> 2U);
        hashValue ^= std::hash<std::uint32_t>{}(key.lloydIterations) + 0x9E3779B97F4A7C15ULL + (hashValue << 6U) + (hashValue >> 2U);
        return hashValue;
    }
};

struct VoronoiGridCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<VoronoiGridCacheKey, VoronoiSphereGrid, VoronoiGridCacheKeyHash> entries;
};

VoronoiGridCacheStorage& getVoronoiGridCacheStorage() {
    static VoronoiGridCacheStorage storage{};
    return storage;
}

} // namespace

VoronoiSphereGrid buildVoronoiSphereGrid(
    double targetCellSpacingKilometers,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations
) {
    const VoronoiGridCacheKey cacheKey{
        std::bit_cast<std::uint64_t>(targetCellSpacingKilometers),
        std::bit_cast<std::uint64_t>(planetRadiusMeters),
        lloydRelaxationIterations,
    };
    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        const auto cachedIterator = storage.entries.find(cacheKey);
        if (cachedIterator != storage.entries.end()) {
            return cachedIterator->second;
        }
    }

    const std::uint32_t refinementPasses =
        resolveGeodesicRefinementPasses(targetCellSpacingKilometers, planetRadiusMeters);

    VoronoiSphereGrid grid{};
    grid.targetCellSpacingKilometers = targetCellSpacingKilometers;
    grid.lloydRelaxationIterations = lloydRelaxationIterations;
    grid.planetRadiusMeters = planetRadiusMeters;
    grid.minimumCellWidthMeters = std::numeric_limits<double>::max();

    std::vector<math::Vector3Double> vertices;
    std::vector<std::array<std::uint32_t, 3>> currentLevelTriangles;
    buildBaseIcosahedron(vertices, currentLevelTriangles);

    // Build hierarchical subdivision tree simultaneously so point location runs in O(log(cellCount)).
    grid.hierarchyNodes.reserve(120000U);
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
        triangle.circumcenterDirection = computeSphericalCircumcenter(
            grid.cellDirections[triangle.vertexIndices[0]],
            grid.cellDirections[triangle.vertexIndices[1]],
            grid.cellDirections[triangle.vertexIndices[2]]
        );
        triangle.centroidDirection = math::normalizeVector(math::addVectors(
            math::addVectors(grid.cellDirections[triangle.vertexIndices[0]], grid.cellDirections[triangle.vertexIndices[1]]),
            grid.cellDirections[triangle.vertexIndices[2]]
        ));

        TriangleHierarchyNode& leafNode = grid.hierarchyNodes[currentLevelNodeIndices[triangleIndex]];
        leafNode.isLeafNode = true;
        leafNode.leafTriangleIndex = triangleIndex;
    }

    // Build CCW incident triangle rings per Voronoi cell (topology stays fixed during Lloyd relaxation).
    std::vector<std::array<std::uint32_t, 6>> orderedIncidentTriangles;
    buildOrderedCellIncidentTriangles(
        grid.totalCellCount,
        grid.cellDirections,
        grid.triangles,
        orderedIncidentTriangles,
        grid.cellPolygonVertexCounts
    );

    // Lloyd centroidal relaxation on S^2 (Du, Gunzburger & Ju 2003).
    std::vector<math::Vector3Double> updatedCellDirections(grid.totalCellCount);
    for (std::uint32_t iterationIndex = 0; iterationIndex < lloydRelaxationIterations; ++iterationIndex) {
        for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
            const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
            const math::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
            math::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};

            for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
                const std::uint8_t nextCornerIndex = static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
                const math::Vector3Double& cornerA =
                    grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
                const math::Vector3Double& cornerB =
                    grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;

                const double subTriangleSolidAngle = computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
                const math::Vector3Double subTriangleCentroid = math::normalizeVector(
                    math::addVectors(math::addVectors(centerDirection, cornerA), cornerB)
                );
                weightedCentroidSum = math::addVectors(
                    weightedCentroidSum,
                    math::scaleVector(subTriangleCentroid, subTriangleSolidAngle)
                );
            }
            updatedCellDirections[cellIndex] = math::normalizeVector(weightedCentroidSum);
        }
        grid.cellDirections.swap(updatedCellDirections);

        for (DelaunayTriangle& triangle : grid.triangles) {
            const math::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
            const math::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
            const math::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];
            triangle.circumcenterDirection = computeSphericalCircumcenter(vertex0, vertex1, vertex2);
            triangle.centroidDirection = math::normalizeVector(math::addVectors(math::addVectors(vertex0, vertex1), vertex2));
        }
    }

    // Refresh hierarchy centroids from relaxed Delaunay triangles.
    for (const std::uint32_t rootNodeIndex : grid.rootHierarchyNodeIndices) {
        refreshHierarchyCentroidsBottomUp(grid, rootNodeIndex);
    }

    // Spatial Morton Z-order permutation of cells improves L1/L2 cache locality in edge-based finite-volume loops.
    std::vector<std::uint32_t> sortedOldCellOrder(grid.totalCellCount);
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        sortedOldCellOrder[cellIndex] = cellIndex;
    }
    std::sort(
        sortedOldCellOrder.begin(),
        sortedOldCellOrder.end(),
        [&](std::uint32_t firstOldIndex, std::uint32_t secondOldIndex) {
            return computeUnitDirectionMortonCode(grid.cellDirections[firstOldIndex]) <
                   computeUnitDirectionMortonCode(grid.cellDirections[secondOldIndex]);
        }
    );

    std::vector<std::uint32_t> oldToNewCellIndex(grid.totalCellCount);
    std::vector<math::Vector3Double> reorderedDirections(grid.totalCellCount);
    std::vector<std::uint8_t> reorderedPolygonCounts(grid.totalCellCount);
    std::vector<std::array<std::uint32_t, 6>> reorderedIncidentTriangles(grid.totalCellCount);
    for (std::uint32_t newCellIndex = 0; newCellIndex < grid.totalCellCount; ++newCellIndex) {
        const std::uint32_t oldCellIndex = sortedOldCellOrder[newCellIndex];
        oldToNewCellIndex[oldCellIndex] = newCellIndex;
        reorderedDirections[newCellIndex] = grid.cellDirections[oldCellIndex];
        reorderedPolygonCounts[newCellIndex] = grid.cellPolygonVertexCounts[oldCellIndex];
        reorderedIncidentTriangles[newCellIndex] = orderedIncidentTriangles[oldCellIndex];
    }
    grid.cellDirections.swap(reorderedDirections);
    grid.cellPolygonVertexCounts.swap(reorderedPolygonCounts);
    orderedIncidentTriangles.swap(reorderedIncidentTriangles);
    for (DelaunayTriangle& triangle : grid.triangles) {
        for (std::uint32_t cornerSlot = 0; cornerSlot < 3U; ++cornerSlot) {
            triangle.vertexIndices[cornerSlot] = oldToNewCellIndex[triangle.vertexIndices[cornerSlot]];
        }
    }

    // Build exact Voronoi polygon corners, tangent bases, Girard spherical areas, and SCVT centroidality metric.
    grid.cellEastTangents.resize(grid.totalCellCount);
    grid.cellNorthTangents.resize(grid.totalCellCount);
    grid.cellAreasSquareMeters.resize(grid.totalCellCount);
    grid.cellInverseAreasPerSquareMeter.resize(grid.totalCellCount);
    grid.cellPolygonCornerDirections.resize(grid.totalCellCount);
    grid.cellNeighborIndices.assign(grid.totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});

    double minimumCellArea = std::numeric_limits<double>::max();
    double maximumCellArea = 0.0;
    double maximumCentroidOffsetMeters = 0.0;
    const double planetRadiusSquared = planetRadiusMeters * planetRadiusMeters;

    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        const math::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
        computeLocalEastNorthTangents(centerDirection, grid.cellEastTangents[cellIndex], grid.cellNorthTangents[cellIndex]);

        const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
        double polygonSolidAngle = 0.0;
        math::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};
        for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
            const std::uint8_t nextCornerIndex = static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
            const math::Vector3Double& cornerA =
                grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
            const math::Vector3Double& cornerB =
                grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;
            grid.cellPolygonCornerDirections[cellIndex][cornerIndex] = cornerA;
            const double subSolidAngle = computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
            polygonSolidAngle += subSolidAngle;
            const math::Vector3Double subCentroid =
                math::normalizeVector(math::addVectors(math::addVectors(centerDirection, cornerA), cornerB));
            weightedCentroidSum = math::addVectors(weightedCentroidSum, math::scaleVector(subCentroid, subSolidAngle));
        }

        const math::Vector3Double exactAreaCentroid = math::normalizeVector(weightedCentroidSum);
        const double centroidOffsetMeters =
            computeGreatCircleArcLengthMeters(centerDirection, exactAreaCentroid, planetRadiusMeters);
        maximumCentroidOffsetMeters = std::max(maximumCentroidOffsetMeters, centroidOffsetMeters);

        const double cellArea = polygonSolidAngle * planetRadiusSquared;
        grid.cellAreasSquareMeters[cellIndex] = cellArea;
        grid.cellInverseAreasPerSquareMeter[cellIndex] = 1.0 / cellArea;
        grid.totalSurfaceAreaSquareMeters += cellArea;
        minimumCellArea = std::min(minimumCellArea, cellArea);
        maximumCellArea = std::max(maximumCellArea, cellArea);
    }
    grid.maximumToMinimumAreaRatio = (minimumCellArea > 0.0) ? (maximumCellArea / minimumCellArea) : 1.0;

    // Pair adjacent Delaunay triangles across shared edges to construct exact orthogonal Voronoi edges.
    struct EdgeAdjacencyRecord {
        std::uint32_t triangleIndex = 0U;
        std::uint32_t edgeSlot = 0U;
    };
    std::unordered_map<std::uint64_t, EdgeAdjacencyRecord> sharedEdgeLookup;
    sharedEdgeLookup.reserve(static_cast<std::size_t>(triangleCount) * 2U);

    std::vector<std::uint8_t> neighborFillCounts(grid.totalCellCount, 0U);
    grid.edges.reserve(static_cast<std::size_t>(triangleCount) * 3U / 2U);

    for (std::uint32_t triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& triangleVertices = grid.triangles[triangleIndex].vertexIndices;
        for (std::uint32_t edgeSlot = 0; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t vertexA = triangleVertices[edgeSlot];
            const std::uint32_t vertexB = triangleVertices[(edgeSlot + 1U) % 3U];
            const std::uint64_t edgeKey = makeOrderedVertexPairKey(vertexA, vertexB);

            const auto foundIterator = sharedEdgeLookup.find(edgeKey);
            if (foundIterator == sharedEdgeLookup.end()) {
                sharedEdgeLookup.emplace(edgeKey, EdgeAdjacencyRecord{triangleIndex, edgeSlot});
            } else {
                const EdgeAdjacencyRecord partnerRecord = foundIterator->second;
                grid.triangles[triangleIndex].neighborTriangleIndices[edgeSlot] = partnerRecord.triangleIndex;
                grid.triangles[partnerRecord.triangleIndex].neighborTriangleIndices[partnerRecord.edgeSlot] = triangleIndex;

                const std::uint32_t firstCellIndex = std::min(vertexA, vertexB);
                const std::uint32_t secondCellIndex = std::max(vertexA, vertexB);

                if (neighborFillCounts[firstCellIndex] < 6U) {
                    grid.cellNeighborIndices[firstCellIndex][neighborFillCounts[firstCellIndex]++] = secondCellIndex;
                }
                if (neighborFillCounts[secondCellIndex] < 6U) {
                    grid.cellNeighborIndices[secondCellIndex][neighborFillCounts[secondCellIndex]++] = firstCellIndex;
                }

                const math::Vector3Double& firstDirection = grid.cellDirections[firstCellIndex];
                const math::Vector3Double& secondDirection = grid.cellDirections[secondCellIndex];
                const math::Vector3Double& voronoiStart = grid.triangles[partnerRecord.triangleIndex].circumcenterDirection;
                const math::Vector3Double& voronoiEnd = grid.triangles[triangleIndex].circumcenterDirection;

                const double voronoiEdgeLengthMeters =
                    computeGreatCircleArcLengthMeters(voronoiStart, voronoiEnd, planetRadiusMeters);
                const double centerDistanceMeters =
                    computeGreatCircleArcLengthMeters(firstDirection, secondDirection, planetRadiusMeters);
                grid.minimumCellWidthMeters = std::min(grid.minimumCellWidthMeters, centerDistanceMeters);

                const math::Vector3Double outwardTangentFromFirst = math::normalizeVector(
                    math::projectOntoTangentPlane(math::subtractVectors(secondDirection, firstDirection), firstDirection)
                );
                const math::Vector3Double outwardTangentFromSecond = math::normalizeVector(
                    math::projectOntoTangentPlane(math::subtractVectors(firstDirection, secondDirection), secondDirection)
                );
                const math::Vector3Double midpointDirection =
                    math::normalizeVector(math::addVectors(voronoiStart, voronoiEnd));

                grid.edges.push_back(VoronoiSphereEdge{
                    firstCellIndex,
                    secondCellIndex,
                    voronoiEdgeLengthMeters,
                    centerDistanceMeters,
                    outwardTangentFromFirst,
                    outwardTangentFromSecond,
                    voronoiStart,
                    voronoiEnd,
                    midpointDirection,
                });
            }
        }
    }

    // Sort undirected edges by firstCellIndex so finite-volume flux sweeps stream sequentially through L1/L2 cache.
    std::sort(
        grid.edges.begin(),
        grid.edges.end(),
        [](const VoronoiSphereEdge& firstEdge, const VoronoiSphereEdge& secondEdge) {
            if (firstEdge.firstCellIndex != secondEdge.firstCellIndex) {
                return firstEdge.firstCellIndex < secondEdge.firstCellIndex;
            }
            return firstEdge.secondCellIndex < secondEdge.secondCellIndex;
        }
    );

    // Populate per-cell incident edge index & sign tables for lock-free GPU compute flux accumulation.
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

    const double meanCellAreaSquareMeters = grid.totalSurfaceAreaSquareMeters / static_cast<double>(grid.totalCellCount);
    grid.meanCellSpacingKilometers = std::sqrt(meanCellAreaSquareMeters) * 1.0e-3;
    grid.maximumCentroidOffsetFraction =
        (grid.minimumCellWidthMeters > 0.0) ? (maximumCentroidOffsetMeters / grid.minimumCellWidthMeters) : 0.0;
    {
        auto& storage = getVoronoiGridCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (storage.entries.size() >= 16U) {
            storage.entries.clear();
        }
        storage.entries.emplace(cacheKey, grid);
    }
    return grid;
}

namespace {

DelaunayBarycentricLocation walkDelaunayFromStartingTriangle(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection,
    std::uint32_t startingTriangleIndex
) noexcept {
    std::uint32_t currentTriangleIndex = startingTriangleIndex;
    double signedVolume0 = 0.0;
    double signedVolume1 = 0.0;
    double signedVolume2 = 0.0;

    for (std::uint32_t walkStep = 0; walkStep < 24U; ++walkStep) {
        const DelaunayTriangle& triangle = grid.triangles[currentTriangleIndex];
        const math::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
        const math::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
        const math::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];

        signedVolume0 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex0, vertex1));
        signedVolume1 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex1, vertex2));
        signedVolume2 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex2, vertex0));

        if (signedVolume0 >= -1.0e-13 && signedVolume1 >= -1.0e-13 && signedVolume2 >= -1.0e-13) {
            break;
        }
        if (signedVolume0 <= signedVolume1 && signedVolume0 <= signedVolume2) {
            currentTriangleIndex = triangle.neighborTriangleIndices[0];
        } else if (signedVolume1 <= signedVolume2) {
            currentTriangleIndex = triangle.neighborTriangleIndices[1];
        } else {
            currentTriangleIndex = triangle.neighborTriangleIndices[2];
        }
    }

    const DelaunayTriangle& matchedTriangle = grid.triangles[currentTriangleIndex];
    const double clampedWeight0 = std::max(0.0, signedVolume1);
    const double clampedWeight1 = std::max(0.0, signedVolume2);
    const double clampedWeight2 = std::max(0.0, signedVolume0);
    const double weightSum = clampedWeight0 + clampedWeight1 + clampedWeight2;
    const double inverseWeightSum = (weightSum > 1.0e-18) ? (1.0 / weightSum) : 1.0;

    const std::array<double, 3> weights = {
        clampedWeight0 * inverseWeightSum,
        clampedWeight1 * inverseWeightSum,
        clampedWeight2 * inverseWeightSum,
    };

    std::uint32_t nearestCellIndex = matchedTriangle.vertexIndices[0];
    double bestVertexDot = math::computeDotProduct(unitDirection, grid.cellDirections[nearestCellIndex]);
    for (std::uint32_t cornerSlot = 1U; cornerSlot < 3U; ++cornerSlot) {
        const std::uint32_t candidateCell = matchedTriangle.vertexIndices[cornerSlot];
        const double candidateDot = math::computeDotProduct(unitDirection, grid.cellDirections[candidateCell]);
        if (candidateDot > bestVertexDot) {
            bestVertexDot = candidateDot;
            nearestCellIndex = candidateCell;
        }
    }

    return DelaunayBarycentricLocation{
        currentTriangleIndex,
        nearestCellIndex,
        matchedTriangle.vertexIndices,
        weights,
    };
}

} // namespace

DelaunayBarycentricLocation locateDelaunayBarycentric(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection
) noexcept {
    // Descend icosahedral hierarchy in O(log(totalCellCount)) dot products.
    std::uint32_t activeNodeIndex = grid.rootHierarchyNodeIndices[0];
    double bestRootDot = -2.0;
    for (const std::uint32_t rootIndex : grid.rootHierarchyNodeIndices) {
        const double alignment = math::computeDotProduct(unitDirection, grid.hierarchyNodes[rootIndex].centroidDirection);
        if (alignment > bestRootDot) {
            bestRootDot = alignment;
            activeNodeIndex = rootIndex;
        }
    }

    while (!grid.hierarchyNodes[activeNodeIndex].isLeafNode) {
        const auto& children = grid.hierarchyNodes[activeNodeIndex].childNodeIndices;
        std::uint32_t bestChild = children[0];
        double bestChildDot = -2.0;
        for (std::uint32_t childSlot = 0; childSlot < 4U; ++childSlot) {
            const std::uint32_t candidateIndex = children[childSlot];
            const double alignment = math::computeDotProduct(unitDirection, grid.hierarchyNodes[candidateIndex].centroidDirection);
            if (alignment > bestChildDot) {
                bestChildDot = alignment;
                bestChild = candidateIndex;
            }
        }
        activeNodeIndex = bestChild;
    }

    return walkDelaunayFromStartingTriangle(grid, unitDirection, grid.hierarchyNodes[activeNodeIndex].leafTriangleIndex);
}

DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection,
    std::uint32_t& hintTriangleIndex
) noexcept {
    if (hintTriangleIndex < static_cast<std::uint32_t>(grid.triangles.size())) {
        const double alignment = math::computeDotProduct(unitDirection, grid.triangles[hintTriangleIndex].centroidDirection);
        if (alignment > 0.85) {
            const DelaunayBarycentricLocation location =
                walkDelaunayFromStartingTriangle(grid, unitDirection, hintTriangleIndex);
            hintTriangleIndex = location.triangleIndex;
            return location;
        }
    }
    const DelaunayBarycentricLocation location = locateDelaunayBarycentric(grid, unitDirection);
    hintTriangleIndex = location.triangleIndex;
    return location;
}

std::uint32_t locateVoronoiCell(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection
) noexcept {
    return locateDelaunayBarycentric(grid, unitDirection).nearestCellIndex;
}

} // namespace derivean::simulation::sphere
