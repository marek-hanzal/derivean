#include "motion-reference/SphereInventory.hpp"
#include "gravity-spheres/SphereGeometry.hpp"
#include "motion-reference/ExactMotion.hpp"
#include <stdexcept>

namespace derivean::simulation::test::motionReference {
namespace {
// Map each equal-volume radial level to its planar faces. Within a sector the fractional
// radius is affine in barycentric coordinates. Integrate its square with Powell and Abel, Eq. 3.3.
double meanSquaredFraction(const world::MaterialVolume& extent, double circumradiusMeters) {
    double sum = 0;
    double squaredLengths = 0;
    for (const auto& corner : extent.cornersMeters) {
        const double fraction = computeVectorLength(corner) / circumradiusMeters;
        sum += fraction;
        squaredLengths += fraction * fraction;
    }
    return (squaredLengths + sum * sum) / 20;
}

world::MaterialPointInput initialPoint(const SphereInventory& inventory, double circumradiusMeters,
                                       const world::MaterialVolume& extent) {
    const double volumeCubicMeters = materialVolumeCubicMeters(extent);
    const double kilograms = densityKilogramsPerCubicMeter * volumeCubicMeters;
    const double pressurePascals =
        inventory.pressureMultiplier * centralPressurePascals * (1 - meanSquaredFraction(extent, circumradiusMeters));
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
        const double circumradiusMeters = computeVectorLength(first);
        // The global corner order from S05 gives matching diagonals on adjacent sector walls.
        world::Vector3Double innerFirst{}, innerSecond{}, innerThird{};
        for (unsigned layer = 1; layer <= inventory.radialLayers; ++layer) {
            const double fraction = static_cast<double>(layer) / inventory.radialLayers;
            const auto outerFirst = scaleVector(first, fraction);
            const auto outerSecond = scaleVector(second, fraction);
            const auto outerThird = scaleVector(third, fraction);
            if (layer > 1) {
                points.push_back(
                    initialPoint(inventory, circumradiusMeters, {{innerFirst, innerSecond, innerThird, outerFirst}}));
                points.push_back(
                    initialPoint(inventory, circumradiusMeters, {{innerSecond, innerThird, outerFirst, outerSecond}}));
            }
            points.push_back(
                initialPoint(inventory, circumradiusMeters, {{innerThird, outerFirst, outerSecond, outerThird}}));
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
