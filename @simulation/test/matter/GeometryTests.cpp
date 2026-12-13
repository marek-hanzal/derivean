#include "SimulationTestSupport.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <bit>

namespace derivean::simulation::test {
int runMaterialGeometryTests() {
    using namespace world;
    int failures = 0;
    // The unit simplex is x+y+z <= 1 in the first octant. Its volume above x=t is (1-t)^3 / 6.
    const MaterialVolume simplex{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    constexpr double tolerance = 2e-14;
    requireSimulationNear(failures, "unit simplex", materialVolumeCubicMeters(simplex), 1.0 / 6, tolerance, "m3");
    for (int step = 0; step <= 16; ++step) {
        const double limit = step / 16.0;
        requireSimulationNear(failures, "axis truncation", intersectVolume(simplex, {{limit, 0, 0}, {1, 1, 1}}),
                              std::pow(1 - limit, 3) / 6.0, tolerance, "m3");
    }
    // Inclusion-exclusion of translated simplices gives an independent six-plane reference.
    const SpaceBox query{{0.06, 0.07, 0.09}, {0.57, 0.52, 0.45}};
    double expected = 0;
    for (unsigned mask = 0; mask < 8; ++mask) {
        const double height =
            1 - ((mask & 1U) ? 0.57 : 0.06) - ((mask & 2U) ? 0.52 : 0.07) - ((mask & 4U) ? 0.45 : 0.09);
        expected += (std::popcount(mask) % 2 ? -1.0 : 1.0) * std::pow(std::max(0.0, height), 3) / 6.0;
    }
    requireSimulationNear(failures, "six cuts", intersectVolume(simplex, query), expected, tolerance, "m3");
    const auto centroid = volumeCentroid(simplex);
    requireSimulationCondition(failures,
                               centroid == Vector3Double{0.25, 0.25, 0.25} && containsPosition(simplex, centroid),
                               "centroid inside");
    requireSimulationCondition(failures, interiorsIntersect(simplex, simplex), "reject coincident inputs");
    auto translated = simplex;
    for (auto& corner : translated.cornersMeters) {
        corner = addVectors(corner, {0.45, 0.45, 0.45});
    }
    requireSimulationCondition(failures, !interiorsIntersect(simplex, translated),
                               "overlapping bounds can contain disjoint matter");
    // Orthogonal support edges meet at their midpoints. No face separates the two tetrahedra.
    const MaterialVolume lower{{Vector3Double{-1, 0, 0.5}, {1, 0, 0.5}, {0, -1, 0}, {0, 1, 0}}};
    for (const double height : {std::nextafter(0.5, 0.0), 0.5, std::nextafter(0.5, 1.0)}) {
        const MaterialVolume upper{{Vector3Double{0, -1, height}, {0, 1, height}, {-1, 0, 1}, {1, 0, 1}}};
        requireSimulationCondition(failures, interiorsIntersect(lower, upper) == (height < 0.5),
                                   "crossing edges separate exactly at contact");
        requireSimulationCondition(failures, interiorsIntersect(upper, lower) == (height < 0.5),
                                   "swapping bodies preserves edge contact");
    }
    return failures;
}
} // namespace derivean::simulation::test
