#include "SimulationTestSupport.hpp"
#include "gravity/SphereFixture.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

using gravitySpheres::assembleCells;
using gravitySpheres::makeCubeCell;
using gravitySpheres::SyntheticCell;
constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

void checkEmptyAndValidation(int& failures) {
    requireSimulationCondition(failures, !gravity::assembleGravityField({}).has_value(),
                               "null material fields rejected");
    requireSimulationCondition(failures, !gravity::gravityAt({}, {}).has_value(), "null gravity field probe rejected");
    requireSimulationCondition(failures, !gravity::gravityMechanics({}).has_value(),
                               "null gravity field mechanics rejected");

    const auto empty = assembleCells({});
    const auto sample = gravity::gravityAt(empty, {10.0, -20.0, 30.0});
    requireSimulationCondition(failures,
                               sample && sample->potentialJoulesPerKilogram == 0.0 &&
                                   sample->accelerationMetersPerSecondSquared == world::Vector3Double{},
                               "empty inventory has zero potential and acceleration");
    const auto mechanics = gravity::gravityMechanics(empty);
    requireSimulationCondition(failures,
                               mechanics && mechanics->volumes.empty() && mechanics->potentialEnergyJoules == 0.0,
                               "empty inventory has zero mechanics");
    requireSimulationCondition(
        failures, !gravity::gravityAt(empty, {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}).has_value(),
        "non-finite probe position rejected");
}

void checkSingleVolume(int& failures) {
    constexpr double massKilograms = 5.0e18;
    constexpr double edgeMeters = 10'000.0;
    const world::Vector3Double centerMeters{1000.0, -2000.0, 3000.0};
    const std::array cells{makeCubeCell(centerMeters, edgeMeters, massKilograms)};
    const auto field = assembleCells(cells);
    const double radiusMeters = gravity::equivalentSphereRadiusMeters(cells[0].volumeCubicMeters);

    const auto mechanics = gravity::gravityMechanics(field);
    requireSimulationCondition(failures, mechanics.has_value() && mechanics->volumes.size() == 1U,
                               "single volume mechanics succeeds");
    const double expectedSelfEnergy = -0.6 * gravitationalConstant * massKilograms * massKilograms / radiusMeters;
    requireSimulationNear(failures, "single volume self energy", mechanics->volumes[0].selfEnergyJoules,
                          expectedSelfEnergy, 1.0e-14 * std::abs(expectedSelfEnergy), "J");
    requireSimulationNear(failures, "single volume total energy", mechanics->potentialEnergyJoules, expectedSelfEnergy,
                          1.0e-14 * std::abs(expectedSelfEnergy), "J");

    const world::Vector3Double exteriorProbe = world::addVectors(centerMeters, {3.0 * radiusMeters, 0.0, 0.0});
    const auto exterior = gravity::gravityAt(field, exteriorProbe).value();
    const double expectedExteriorPotential = -gravitationalConstant * massKilograms / (3.0 * radiusMeters);
    const double expectedExteriorAcceleration =
        -gravitationalConstant * massKilograms / (9.0 * radiusMeters * radiusMeters);
    requireSimulationNear(failures, "single volume exterior potential", exterior.potentialJoulesPerKilogram,
                          expectedExteriorPotential, 1.0e-14 * std::abs(expectedExteriorPotential), "J/kg");
    requireSimulationNear(failures, "single volume exterior acceleration",
                          exterior.accelerationMetersPerSecondSquared.coordinateX, expectedExteriorAcceleration,
                          1.0e-14 * std::abs(expectedExteriorAcceleration), "m/s^2");
}

void checkPairSymmetryAndActionReaction(int& failures) {
    const std::array pair{makeCubeCell({0.0, 0.0, 0.0}, 1000.0, 2.0e16),
                          makeCubeCell({5000.0, 0.0, 0.0}, 2000.0, 7.0e16)};
    const auto field = assembleCells(pair);
    const auto mechanics = gravity::gravityMechanics(field).value();
    const world::Vector3Double totalForce =
        world::addVectors(mechanics.volumes[0].forceNewtons, mechanics.volumes[1].forceNewtons);
    requireSimulationNear(failures, "action-reaction force sum", world::computeVectorLength(totalForce), 0.0,
                          1.0e-12 * world::computeVectorLength(mechanics.volumes[0].forceNewtons), "N");
    const double expectedPairForce = gravitationalConstant * 2.0e16 * 7.0e16 / (5000.0 * 5000.0);
    requireSimulationNear(failures, "Newton pair force", mechanics.volumes[0].forceNewtons.coordinateX,
                          expectedPairForce, 1.0e-13 * expectedPairForce, "N");
}

} // namespace

int runGravityFieldTests() {
    int failures = 0;
    checkEmptyAndValidation(failures);
    checkSingleVolume(failures);
    checkPairSymmetryAndActionReaction(failures);
    return failures;
}

} // namespace derivean::simulation::test
