#include "SimulationTestSupport.hpp"
#include "gravity/SphereFixture.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {
using gravitySpheres::assemblePoints;
using gravitySpheres::makeTetrahedronPoint;
constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

void checkEmptyAndValidation(int& failures) {
    requireSimulationCondition(failures, !gravity::assembleGravityField({}).has_value(),
                               "null material fields rejected");
    requireSimulationCondition(failures, !gravity::gravityAt({}, {}).has_value(), "null gravity field probe rejected");
    requireSimulationCondition(failures, !gravity::gravityMechanics({}).has_value(),
                               "null gravity field mechanics rejected");

    const auto empty = assemblePoints({});
    const auto sample = gravity::gravityAt(empty, {10.0, -20.0, 30.0});
    requireSimulationCondition(failures,
                               sample && sample->potentialJoulesPerKilogram == 0.0 &&
                                   sample->accelerationMetersPerSecondSquared == world::Vector3Double{},
                               "empty inventory has zero potential and acceleration");
    const auto mechanics = gravity::gravityMechanics(empty);
    requireSimulationCondition(failures,
                               mechanics && mechanics->volumes.empty() && mechanics->potentialEnergyJoules == 0.0 &&
                                   mechanics->field == empty,
                               "empty inventory has zero mechanics");
    requireSimulationCondition(
        failures, !gravity::gravityAt(empty, {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}).has_value(),
        "non-finite probe position rejected");
}

void checkSingleVolume(int& failures) {
    constexpr double massKilograms = 5.0e18;
    constexpr double edgeMeters = 10'000.0;
    const world::Vector3Double centerMeters{1000.0, -2000.0, 3000.0};
    const std::array points{makeTetrahedronPoint(centerMeters, edgeMeters, massKilograms)};
    const auto field = assemblePoints(points);
    const double volumeCubicMeters = world::materialVolumeCubicMeters(points.front().extent);
    const double radiusMeters = gravity::equivalentSphereRadiusMeters(volumeCubicMeters);

    const auto mechanics = gravity::gravityMechanics(field);
    requireSimulationCondition(failures, mechanics.has_value() && mechanics->volumes.size() == 1,
                               "single volume mechanics succeeds");
    const double expectedSelfEnergy = -0.6 * gravitationalConstant * massKilograms * massKilograms / radiusMeters;
    requireSimulationNear(failures, "single volume self energy", mechanics->volumes[0].selfEnergyJoules,
                          expectedSelfEnergy, 1.0e-14 * std::abs(expectedSelfEnergy), "J");
    requireSimulationNear(failures, "single volume total energy", mechanics->potentialEnergyJoules, expectedSelfEnergy,
                          1.0e-14 * std::abs(expectedSelfEnergy), "J");
    requireSimulationCondition(failures,
                               mechanics->volumes[0].forceNewtons == world::Vector3Double{} &&
                                   mechanics->volumes[0].torqueAboutCentroidNewtonMeters == world::Vector3Double{},
                               "single volume has zero self force and torque");

    const world::Vector3Double direction = world::normalizeVector({2.0, -3.0, 6.0});
    for (double factor : {0.0, 0.25, 0.75, 1.0 - 1.0e-7, 1.0, 1.0 + 1.0e-7, 2.5, 10.0}) {
        const double distanceMeters = factor * radiusMeters;
        const auto probe = world::addVectors(centerMeters, world::scaleVector(direction, distanceMeters));
        const auto sample = gravity::gravityAt(field, probe);
        requireSimulationCondition(failures, sample.has_value(), "single volume probe succeeds");
        const double expectedPotential =
            factor < 1.0 ? -gravitationalConstant * massKilograms * (3.0 - factor * factor) / (2.0 * radiusMeters)
                         : -gravitationalConstant * massKilograms / distanceMeters;
        const double expectedAccelerationMagnitude =
            factor < 1.0
                ? gravitationalConstant * massKilograms * distanceMeters / (radiusMeters * radiusMeters * radiusMeters)
                : gravitationalConstant * massKilograms / (distanceMeters * distanceMeters);
        const auto expectedAcceleration = world::scaleVector(direction, -expectedAccelerationMagnitude);
        requireSimulationNear(failures, std::format("single volume potential at {} R", factor).c_str(),
                              sample->potentialJoulesPerKilogram, expectedPotential,
                              1.0e-14 * std::abs(expectedPotential), "J/kg");
        const double accelerationDifference = world::computeVectorLength(
            world::subtractVectors(sample->accelerationMetersPerSecondSquared, expectedAcceleration));
        requireSimulationNear(failures, std::format("single volume acceleration at {} R", factor).c_str(),
                              accelerationDifference, 0.0, 1.0e-14 * std::max(expectedAccelerationMagnitude, 1.0e-30),
                              "m/s^2");
    }

    const auto insideBoundary =
        gravity::gravityAt(
            field, world::addVectors(centerMeters, world::scaleVector(direction, radiusMeters * (1.0 - 1.0e-7))))
            .value();
    const auto outsideBoundary =
        gravity::gravityAt(
            field, world::addVectors(centerMeters, world::scaleVector(direction, radiusMeters * (1.0 + 1.0e-7))))
            .value();
    requireSimulationNear(failures, "continuous potential across equivalent radius",
                          insideBoundary.potentialJoulesPerKilogram, outsideBoundary.potentialJoulesPerKilogram,
                          1.0e-6 * std::abs(outsideBoundary.potentialJoulesPerKilogram), "J/kg");
    requireSimulationNear(
        failures, "continuous acceleration across equivalent radius",
        world::computeVectorLength(world::subtractVectors(insideBoundary.accelerationMetersPerSecondSquared,
                                                          outsideBoundary.accelerationMetersPerSecondSquared)),
        0.0, 1.0e-6 * world::computeVectorLength(outsideBoundary.accelerationMetersPerSecondSquared), "m/s^2");
}

void checkTwoBodyAndMultiBodyNewtonThirdLaw(int& failures) {
    const std::array exteriorPair{makeTetrahedronPoint({0.0, 0.0, 0.0}, 1000.0, 2.0e16),
                                  makeTetrahedronPoint({5000.0, 0.0, 0.0}, 2000.0, 7.0e16)};
    const auto exterior = gravity::gravityMechanics(assemblePoints(exteriorPair)).value();
    const double expectedForceX = gravitationalConstant * 2.0e16 * 7.0e16 / (5000.0 * 5000.0);
    requireSimulationNear(failures, "two-body exterior force X", exterior.volumes[0].forceNewtons.coordinateX,
                          expectedForceX, 1.0e-14 * expectedForceX, "N");
    requireSimulationCondition(
        failures, exterior.volumes[0].forceNewtons == world::scaleVector(exterior.volumes[1].forceNewtons, -1.0),
        "two-body exterior forces are strictly antisymmetric");

    const std::array softenedPair{makeTetrahedronPoint({0.0, 0.0, 0.0}, 10'000.0, 3.0e16),
                                  makeTetrahedronPoint({1000.0, 500.0, -250.0}, 12'000.0, 5.0e16)};
    const auto softened = gravity::gravityMechanics(assemblePoints(softenedPair)).value();
    requireSimulationCondition(
        failures, softened.volumes[0].forceNewtons == world::scaleVector(softened.volumes[1].forceNewtons, -1.0),
        "two-body softened forces are strictly antisymmetric");

    const world::MaterialVolume sliverVolume{
        {world::Vector3Double{0.0, 0.0, 0.0}, {1.0e6, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    const std::array sliverPair{world::MaterialPointInput{sliverVolume, {{1, 1.0e12}}, 0.0, {}},
                                makeTetrahedronPoint({0.0, 0.0, 10.0}, 2.0, 2.0e12)};
    const auto sliver = gravity::gravityMechanics(assemblePoints(sliverPair));
    requireSimulationCondition(failures,
                               sliver && sliver->volumes[0].forceNewtons ==
                                             world::scaleVector(sliver->volumes[1].forceNewtons, -1.0),
                               "high-aspect-ratio sliver tetrahedron evaluates finitely and antisymmetrically");

    std::vector<world::MaterialPointInput> cluster;
    cluster.reserve(64);
    for (std::size_t index = 0; index < 64; ++index) {
        const double angle = 0.37 * static_cast<double>(index);
        const double radius = 20'000.0 + 4000.0 * static_cast<double>(index % 7);
        const world::Vector3Double center{radius * std::cos(angle), radius * std::sin(angle),
                                          3500.0 * (static_cast<double>(index % 9) - 4.0)};
        cluster.push_back(makeTetrahedronPoint(center, 1500.0 + 200.0 * static_cast<double>(index % 5),
                                               1.0e15 * (1.0 + static_cast<double>(index % 11))));
    }
    const auto clusterMechanics = gravity::gravityMechanics(assemblePoints(cluster)).value();
    world::Vector3Double netForce{};
    double forceMagnitudeSum = 0.0;
    for (const auto& volume : clusterMechanics.volumes) {
        netForce = world::addVectors(netForce, volume.forceNewtons);
        forceMagnitudeSum += world::computeVectorLength(volume.forceNewtons);
    }
    requireSimulationNear(failures, "64-body direct net force", world::computeVectorLength(netForce), 0.0,
                          1.0e-14 * forceMagnitudeSum, "N");
}
} // namespace

int runGravityFieldTests() {
    int failures = 0;
    checkEmptyAndValidation(failures);
    checkSingleVolume(failures);
    checkTwoBodyAndMultiBodyNewtonThirdLaw(failures);
    return failures;
}
} // namespace derivean::simulation::test
