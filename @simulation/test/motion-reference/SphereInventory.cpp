#include "motion-reference/SphereInventory.hpp"
#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-reference/Compare.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "motion-reference/SphereConditions.hpp"
#include <stdexcept>

namespace derivean::simulation::test::motionReference {
namespace {
// Preserve the spherical mean on each similar triangular section. Three edge midpoints integrate
// squared Euclidean radius exactly on a triangle (docs/motion-sphere.md).
double meanFaceRadiusSquared(const hydrostatic::ShellFace& face) {
    double sum = 0;
    for (std::size_t edge = 0; edge < 3; ++edge) {
        sum += computeVectorLengthSquared(addVectors(face[edge], face[(edge + 1) % 3]));
    }
    return sum / 12;
}

// Powell and Abel, Eq. 3.3. Integrate the quadratic over each actual tetrahedron.
double meanSquaredRadius(const world::MaterialVolume& extent) {
    world::Vector3Double sum{};
    double squaredLengths = 0;
    for (const auto& corner : extent.cornersMeters) {
        sum = addVectors(sum, corner);
        squaredLengths += computeVectorLengthSquared(corner);
    }
    return (squaredLengths + computeVectorLengthSquared(sum)) / 20;
}

world::MaterialPointInput initialPoint(const SphereInventory& inventory, double faceRadiusSquared,
                                       const world::MaterialVolume& extent) {
    const double volumeCubicMeters = materialVolumeCubicMeters(extent);
    const double kilograms = densityKilogramsPerCubicMeter * volumeCubicMeters;
    const double pressurePascals =
        inventory.pressureMultiplier * centralPressurePascals() * (1 - meanSquaredRadius(extent) / faceRadiusSquared);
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
    const auto faces = hydrostatic::unitShellSurface(inventory.angularLevel);
    world::CompensatedSum volume;
    for (const auto& [first, second, third] : faces) {
        accumulate(volume, world::materialVolumeCubicMeters({{world::Vector3Double{}, first, second, third}}));
    }
    const double scale = std::cbrt(massKilograms / (densityKilogramsPerCubicMeter * combined(volume)));
    std::vector<world::MaterialPointInput> points;
    for (const auto& face : faces) {
        const double faceRadiusSquared = meanFaceRadiusSquared(face) * scale * scale;
        // S06's line order fixes matching diagonals on adjacent walls and opposite sides of the body.
        world::Vector3Double innerFirst{}, innerSecond{}, innerThird{};
        for (unsigned layer = 1; layer <= inventory.radialLayers; ++layer) {
            const double radiusMeters = scale * layer / inventory.radialLayers;
            const auto outerFirst = scaleVector(face[0], radiusMeters);
            const auto outerSecond = scaleVector(face[1], radiusMeters);
            const auto outerThird = scaleVector(face[2], radiusMeters);
            if (layer > 1) {
                points.push_back(
                    initialPoint(inventory, faceRadiusSquared, {{innerFirst, innerSecond, innerThird, outerFirst}}));
                points.push_back(
                    initialPoint(inventory, faceRadiusSquared, {{innerSecond, innerThird, outerFirst, outerSecond}}));
            }
            points.push_back(
                initialPoint(inventory, faceRadiusSquared, {{innerThird, outerFirst, outerSecond, outerThird}}));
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
    compare("initial sphere mass", world::componentMassKilograms((*sphere)->fields->components), massKilograms,
            1e-14 * massKilograms, "kg");
    return *sphere;
}
} // namespace derivean::simulation::test::motionReference
