#pragma once

#include "math/schema/Vector3Double.hpp"
#include "sphere/schema/DelaunayTriangle.hpp"
#include "sphere/schema/TriangleHierarchyNode.hpp"
#include "sphere/schema/VoronoiSphereEdge.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphere {

// Authoritative Spherical Centroidal Voronoi Tessellation (SCVT) with dual Delaunay triangulation
// (Du, Gunzburger & Ju 2003; Ringler et al. 2010 MPAS). Parameterized strictly in physical kilometers.
struct VoronoiSphereGrid {
    double targetCellSpacingKilometers = 110.0;
    double meanCellSpacingKilometers = 0.0;
    std::uint32_t lloydRelaxationIterations = 0U;
    std::uint32_t totalCellCount = 0U;
    double planetRadiusMeters = 0.0;
    double minimumCellWidthMeters = 0.0;
    double maximumToMinimumAreaRatio = 1.0;
    double maximumCentroidOffsetFraction = 0.0;
    double totalSurfaceAreaSquareMeters = 0.0;

    std::vector<math::Vector3Double> cellDirections;
    std::vector<math::Vector3Double> cellEastTangents;
    std::vector<math::Vector3Double> cellNorthTangents;
    std::vector<double> cellAreasSquareMeters;
    std::vector<math::Vector3Double> cellNormalIntegrals; // First moments over the unit sphere.
    std::vector<double> cellInverseAreasPerSquareMeter;

    // Each Voronoi polygon has 5 vertices (the 12 icosahedral pentagons) or 6 vertices (hexagons), ordered CCW outward.
    std::vector<std::uint8_t> cellPolygonVertexCounts;
    std::vector<std::array<math::Vector3Double, 6>> cellPolygonCornerDirections;
    std::vector<std::array<std::uint32_t, 6>> cellNeighborIndices;

    // Per-cell incident edge table for lock-free exact antisymmetric GPU/CPU finite-volume updates.
    std::vector<std::array<std::uint32_t, 6>> cellIncidentEdgeIndices;
    std::vector<std::array<std::int8_t, 6>> cellIncidentEdgeSigns;

    std::vector<VoronoiSphereEdge> edges;
    std::vector<DelaunayTriangle> triangles;
    std::vector<TriangleHierarchyNode> hierarchyNodes;
    std::array<std::uint32_t, 20> rootHierarchyNodeIndices{};
};

} // namespace derivean::simulation::sphere
