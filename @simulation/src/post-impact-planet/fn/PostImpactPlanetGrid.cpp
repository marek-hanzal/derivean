#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

const sphere::VoronoiSphereGrid& postImpactPlanetGrid() {
    // Request half the base edge arc, the builder's first geodesic subdivision.
    const double halfEdgeKilometers = 0.5 * (surfaceRadiusMeters / 1000.0) * std::acos(1.0 / std::sqrt(5.0));
    static const auto grid = sphere::buildVoronoiSphereGrid(halfEdgeKilometers, surfaceRadiusMeters);
    return grid;
}

std::size_t locatePostImpactPlanetRegion(math::Vector3Double direction) {
    const auto& grid = postImpactPlanetGrid();
    std::size_t closestRegion = 0U;
    double closestDot = math::computeDotProduct(grid.cellDirections.front(), direction);
    for (std::size_t region = 1U; region < grid.cellDirections.size(); ++region) {
        const double dot = math::computeDotProduct(grid.cellDirections[region], direction);
        if (dot > closestDot) {
            closestDot = dot;
            closestRegion = region;
        }
    }
    return closestRegion;
}

} // namespace derivean::simulation::postImpact
