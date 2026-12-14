#include "motion-reference/SphereInventory.hpp"
#include "gravity-spheres/SphereGeometry.hpp"
#include "motion-reference/ExactMotion.hpp"
#include <stdexcept>

namespace derivean::simulation::test::motionReference {
namespace {
// Powell and Abel, Eq. 3.3. Integrate the quadratic before storing a cell average.
double meanSquaredRadiusMetersSquared(const world::MaterialVolume& extent) {
    world::Vector3Double sum{};
    double squaredLengths = 0;
    for (const auto& corner : extent.cornersMeters) {
        sum = addVectors(sum, corner);
        squaredLengths += computeVectorLengthSquared(corner);
    }
    return (squaredLengths + computeVectorLengthSquared(sum)) / 20;
}

world::MaterialPointInput initialPoint(const SphereInventory& inventory, const world::MaterialVolume& extent) {
    const double volumeCubicMeters = materialVolumeCubicMeters(extent);
    const double kilograms = densityKilogramsPerCubicMeter * volumeCubicMeters;
    const double pressurePascals =
        inventory.pressureMultiplier * centralPressurePascals *
        (1 - meanSquaredRadiusMetersSquared(extent) / (initialRadiusMeters * initialRadiusMeters));
    if (!(pressurePascals > 0)) {
        throw std::runtime_error("Sphere tessellation cannot represent the prescribed positive mean pressure");
    }
    return {extent,
            {{1, kilograms}},
            pressurePascals * volumeCubicMeters / (heatCapacityRatio - 1),
            scaleVector(inventory.velocityMetersPerSecond, kilograms)};
}
} // namespace

world::MatterView initialSphere(const SphereInventory& inventory) {
    const auto sectors =
        gravitySpheres::sphereVolumes(initialRadiusMeters, inventory.angularLevel, gravitySpheres::Shape::solid);
    std::vector<world::MaterialPointInput> points;
    for (const auto& sector : sectors) {
        const auto& [center, first, second, third] = sector.cornersMeters;
        // The global corner order from S05 gives matching diagonals on adjacent sector walls.
        world::Vector3Double innerFirst{}, innerSecond{}, innerThird{};
        for (unsigned layer = 1; layer <= inventory.radialLayers; ++layer) {
            const double fraction = static_cast<double>(layer) / inventory.radialLayers;
            const auto outerFirst = scaleVector(first, fraction);
            const auto outerSecond = scaleVector(second, fraction);
            const auto outerThird = scaleVector(third, fraction);
            if (layer > 1) {
                points.push_back(initialPoint(inventory, {{innerFirst, innerSecond, innerThird, outerFirst}}));
                points.push_back(initialPoint(inventory, {{innerSecond, innerThird, outerFirst, outerSecond}}));
            }
            points.push_back(initialPoint(inventory, {{innerThird, outerFirst, outerSecond, outerThird}}));
            innerFirst = outerFirst;
            innerSecond = outerSecond;
            innerThird = outerThird;
        }
    }
    constexpr double limitMeters = 2'400'000;
    constexpr world::SpatialLayout layout{
        {{-limitMeters, -limitMeters, -limitMeters}, {limitMeters, limitMeters, limitMeters}}, 200'000, 1'000'000};
    auto sphere = world::makeMatterView(points, 0, layout);
    if (!sphere) {
        throw std::runtime_error("Initial motion reference sphere: " + sphere.error());
    }
    return *sphere;
}
} // namespace derivean::simulation::test::motionReference
