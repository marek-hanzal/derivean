#include "LavaSampleTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/constant/VoxelSize.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runLavaOverlapTests() {
    using namespace lavaSample;
    using namespace world;
    int failures = 0;
    constexpr double radiusMeters = planet::planetReferenceRadiusMeters;
    constexpr double supportMeters = 16. * std::numbers::sqrt3;
    constexpr double volumeCubicMeters = 24576. * std::numbers::pi;
    const double across = std::sqrt(376.) / radiusMeters;
    const double up = std::sqrt(1. - across * across);
    const auto inventory = singleCellLava(failures, radiusMeters,
                                          {
                                              {{-across, 0., up}, supportMeters, volumeCubicMeters},
                                              {{across, 0., up}, supportMeters, volumeCubicMeters},
                                          });

    // Both caps cover the cube. In the tangent plane their sum in equivalent metres is
    // 192 * ((392 - x² - y²)² + 4 * 376 * x²) / 768². At (±4, ±4) it equals the
    // centre value, 50 + 1/48 m. The floor clears this tangent but cuts both flanks.
    constexpr double floorHeightMeters = 50. + 1. / 48. + .25;
    const MetricCube cube{{0., 0., radiusMeters + floorHeightMeters + 4.}, axes, 8.};
    const MetricCube voxel{{3.5, 0., radiusMeters + floorHeightMeters + .25}, axes, voxelEdgeMeters};
    const auto point = materialAtPoint(inventory, voxel.centerMeters);
    requireSimulationCondition(failures, point.state == MaterialState::Single,
                               "The point inside the 8 m cube lies 2.42 m below the overlapping lava surface");
    const auto sample = sampleMaterial(inventory, {}, voxel);
    requireSimulationCondition(failures,
                               sample && sample->shares.size() == 1 && sample->shares.front().region == point &&
                                   sample->contacts.empty(),
                               "The whole voxel belongs to the same rock as its centre");
    requireSimulationCondition(failures, !sampleMaterial(inventory, {}, cube),
                               "Three subdivisions cannot resolve the saddle inside both lava supports");
    return failures;
}

} // namespace derivean::simulation::test
