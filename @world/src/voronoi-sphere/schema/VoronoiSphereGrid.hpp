#pragma once

#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/DelaunayTriangle.hpp"
#include "voronoi-sphere/schema/TriangleHierarchyNode.hpp"
#include "voronoi-sphere/schema/VoronoiSphereEdge.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::world::voronoiSphere {

// Authoritative Spherical Centroidal Voronoi Tessellation (SCVT) with dual Delaunay triangulation
// (Du, Gunzburger & Ju 2003; Ringler et al. 2010 MPAS). Unit-sphere solid angles and edge arcs
// remain invariant while radial column heights evolve dynamically.
struct VoronoiSphereGrid {
    std::uint32_t subdivisionLevel = 0U;
    double targetCellSpacingKilometers = 110.0;
    double meanCellSpacingKilometers = 0.0;
    std::uint32_t lloydRelaxationIterations = 0U;
    std::uint32_t totalCellCount = 0U;
    double planetRadiusMeters = 0.0;
    double minimumCellWidthMeters = 0.0;
    double maximumToMinimumAreaRatio = 1.0;
    double maximumCentroidOffsetFraction = 0.0;
    double totalSurfaceAreaSquareMeters = 0.0;

    std::vector<core::Vector3Double> cellDirections;
    std::vector<core::Vector3Double> cellEastTangents;
    std::vector<core::Vector3Double> cellNorthTangents;
    std::vector<double> cellSolidAnglesSteradians;
    std::vector<double> cellAreasSquareMeters;
    std::vector<core::Vector3Double> cellNormalIntegrals;
    std::vector<double> cellInverseAreasPerSquareMeter;

    // Each Voronoi polygon has 5 vertices (the 12 icosahedral pentagons) or 6 vertices (hexagons), ordered CCW outward.
    std::vector<std::uint8_t> cellPolygonVertexCounts;
    std::vector<std::array<core::Vector3Double, 6>> cellPolygonCornerDirections;
    std::vector<std::array<std::uint32_t, 6>> cellNeighborIndices;

    // Per-cell incident edge table for lock-free exact antisymmetric finite-volume updates.
    std::vector<std::array<std::uint32_t, 6>> cellIncidentEdgeIndices;
    std::vector<std::array<std::int8_t, 6>> cellIncidentEdgeSigns;

    std::vector<VoronoiSphereEdge> edges;
    std::vector<DelaunayTriangle> triangles;
    std::vector<TriangleHierarchyNode> hierarchyNodes;
    std::array<std::uint32_t, 20> rootHierarchyNodeIndices{};
};

} // namespace derivean::world::voronoiSphere
