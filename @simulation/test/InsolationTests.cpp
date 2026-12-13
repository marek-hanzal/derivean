#include "SimulationTestSupport.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include "world-vector/fn/SphericalArea.hpp"
#include <array>
#include <numbers>

namespace derivean::simulation::test {

int runInsolationTests() {
    using namespace math;
    int failures = 0;
    constexpr double quarterDisk = std::numbers::pi / 4.0;
    constexpr std::array octant{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}};
    requireSimulationNear(failures, "Octant solid angle",
                          world::computeSphericalTriangleSolidAngle(octant[0], octant[1], octant[2]),
                          std::numbers::pi / 2.0, 1.0e-14, "sr");
    const auto projected = [&](const Vector3Double& sun) {
        return insolation::projectedSunlitSolidAngle(octant, normalizeVector(sun));
    };
    requireSimulationNear(failures, "Octant projects to a quarter disk with an edge on the horizon",
                          projected({0, 0, 1}), quarterDisk, 1.0e-14, "sr");
    requireSimulationCondition(failures, projected({0, 0, -1}) == 0.0 && projected({-1, -1, -1}) == 0.0,
                               "Night has zero flux even on a grazing edge");
    requireSimulationNear(failures, "Fully illuminated octant", projected({1, 1, 1}), quarterDisk * std::numbers::sqrt3,
                          1.0e-14, "sr");
    // Integrate cos(longitude + pi/4) from 0 to pi/4 and cos²(latitude) from 0 to pi/2.
    requireSimulationNear(failures, "Terminator through one vertex and the cell center", projected({1, -1, 0}),
                          quarterDisk * (1.0 - 1.0 / std::numbers::sqrt2), 1.0e-14, "sr");
    // The projected cap is a 60-degree sector minus two projected 45-degree sectors.
    requireSimulationNear(failures, "Two edge crossings with the cell center in darkness", projected({-1, -1, 1}),
                          std::numbers::pi / 6.0 - quarterDisk / std::numbers::sqrt3, 1.0e-14, "sr");
    return failures;
}

} // namespace derivean::simulation::test
