#include "SimulationTestSupport.hpp"
#include "sphere-bvh/fn/BuildSphereBvh.hpp"
#include "sphere-bvh/fn/QuerySphereBvh.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <vector>

namespace derivean::simulation::test {

int runSphereBvhTests() {
    using namespace world;
    using namespace world::voronoiSphere;
    using namespace world::sphereBvh;
    int failures = 0;

    constexpr double planetRadiusMeters = 6.371e6;
    const auto grid = buildVoronoiSphereGridForSubdivisionLevel(3U, planetRadiusMeters);
    std::vector<double> surfaceRadii(grid.totalCellCount, planetRadiusMeters);
    const auto bvh = buildSphereBvh(grid, surfaceRadii);
    requireSimulationCondition(failures, !bvh.nodes.empty(), "4-ary Sphere-BVH built non-empty hierarchy");

    const Vector3Double rayOrigin{0.0, 0.0, 3.0 * planetRadiusMeters};
    const Vector3Double rayDirection{0.0, 0.0, -1.0};
    const auto hit = traceSurfaceRay(bvh, grid, surfaceRadii, 8U, rayOrigin, rayDirection);
    requireSimulationCondition(failures, hit.has_value(), "on-axis ray hits Voronoi planet surface");
    if (hit) {
        requireSimulationNear(failures, "ray hit distance", hit->rayDistanceMeters, 2.0 * planetRadiusMeters, 1.0, "m");
        const std::uint32_t expectedColumn = locateVoronoiCell(grid, {0.0, 0.0, 1.0});
        requireSimulationCondition(failures, hit->columnIndex == expectedColumn,
                                   "4-ary Sphere-BVH hit matches Delaunay cell lookup");
    }

    const Vector3Double missOrigin{0.0, 2.0 * planetRadiusMeters, 3.0 * planetRadiusMeters};
    const auto miss = traceSurfaceRay(bvh, grid, surfaceRadii, 8U, missOrigin, rayDirection);
    requireSimulationCondition(failures, !miss.has_value(), "off-limb ray misses Voronoi planet cleanly");

    const auto nearby = queryColumnsInSphere(bvh, {planetRadiusMeters, 0.0, 0.0}, 1.0e6);
    requireSimulationCondition(failures, !nearby.empty() && nearby.size() < grid.totalCellCount,
                               "sphere overlap query returns localized column subset");
    return failures;
}

} // namespace derivean::simulation::test
