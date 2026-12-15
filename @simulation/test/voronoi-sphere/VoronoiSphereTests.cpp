#include "SimulationTestSupport.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runVoronoiSphereTests() {
    using namespace world;
    using namespace world::voronoiSphere;
    int failures = 0;

    constexpr double earthRadiusMeters = 6.371e6;
    const auto coarseGrid = buildVoronoiSphereGridForSubdivisionLevel(1U, earthRadiusMeters);
    requireSimulationCondition(failures, coarseGrid.totalCellCount == 42U, "level 1 has 42 Voronoi cells");
    requireSimulationCondition(failures, coarseGrid.triangles.size() == 80U, "level 1 has 80 Delaunay triangles");
    requireSimulationCondition(failures, coarseGrid.edges.size() == 120U, "level 1 has 120 dual edges");

    const auto standardGrid = buildVoronoiSphereGridForSubdivisionLevel(4U, earthRadiusMeters);
    requireSimulationCondition(failures, standardGrid.totalCellCount == 2562U, "level 4 has 2,562 Voronoi cells");

    double solidAngleSum = 0.0;
    for (double solidAngle : standardGrid.cellSolidAnglesSteradians) {
        solidAngleSum += solidAngle;
    }
    requireSimulationNear(failures, "Girard solid angles sum to 4 pi", solidAngleSum, 4.0 * std::numbers::pi, 1.0e-11,
                          "sr");

    // Every cell center direction must locate back to its own exact cell index in O(log N).
    bool allSelfLocated = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < standardGrid.totalCellCount; ++cellIndex) {
        if (locateVoronoiCell(standardGrid, standardGrid.cellDirections[cellIndex]) != cellIndex) {
            allSelfLocated = false;
            break;
        }
    }
    requireSimulationCondition(failures, allSelfLocated, "every Voronoi cell center self-locates via 20-root walk");

    // Verify incident edge sign antisymmetry.
    bool antisymmetric = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < coarseGrid.totalCellCount; ++cellIndex) {
        const std::uint8_t count = coarseGrid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < count; ++slot) {
            const std::uint32_t edgeIndex = coarseGrid.cellIncidentEdgeIndices[cellIndex][slot];
            const std::int8_t sign = coarseGrid.cellIncidentEdgeSigns[cellIndex][slot];
            const auto& edge = coarseGrid.edges[edgeIndex];
            if (!((edge.firstCellIndex == cellIndex && sign == 1) ||
                  (edge.secondCellIndex == cellIndex && sign == -1))) {
                antisymmetric = false;
            }
        }
    }
    requireSimulationCondition(failures, antisymmetric, "incident edge tables are strictly antisymmetric");
    return failures;
}

} // namespace derivean::simulation::test
