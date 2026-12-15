#include "SimulationTestSupport.hpp"
#include "gravity/SphereFixture.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <format>
#include <vector>

namespace derivean::simulation::test {
namespace {

using gravitySpheres::assembleCells;
using gravitySpheres::makeCubeCell;
using gravitySpheres::SyntheticCell;
constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

void checkHollowVoronoiShellTheorem(int& failures) {
    constexpr double shellRadiusMeters = 1.0e6;
    const auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(3U, shellRadiusMeters);
    const double totalMassKilograms = 6.0e21;
    std::vector<SyntheticCell> shellCells;
    shellCells.reserve(grid.totalCellCount);
    double totalArea = grid.totalSurfaceAreaSquareMeters;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const double share = grid.cellAreasSquareMeters[column] / totalArea;
        const world::Vector3Double position = world::scaleVector(grid.cellDirections[column], shellRadiusMeters);
        shellCells.push_back(makeCubeCell(position, 4.0e4, totalMassKilograms * share));
    }
    const auto shellField = assembleCells(shellCells);
    const double surfaceGravity = gravitationalConstant * totalMassKilograms / (shellRadiusMeters * shellRadiusMeters);

    const auto centerSample = gravity::gravityAt(shellField, {0.0, 0.0, 0.0}).value();
    requireSimulationNear(failures, "hollow shell center acceleration",
                          world::computeVectorLength(centerSample.accelerationMetersPerSecondSquared), 0.0,
                          5.0e-3 * surfaceGravity, "m/s^2");

    for (double radiusMultiplier : {1.5, 3.0}) {
        const double radius = radiusMultiplier * shellRadiusMeters;
        const world::Vector3Double direction = world::normalizeVector({1.0, 2.0, -2.0});
        const auto exteriorSample = gravity::gravityAt(shellField, world::scaleVector(direction, radius)).value();
        const double expectedAcceleration = gravitationalConstant * totalMassKilograms / (radius * radius);
        const double expectedPotential = -gravitationalConstant * totalMassKilograms / radius;
        const double difference = world::computeVectorLength(world::subtractVectors(
            exteriorSample.accelerationMetersPerSecondSquared, world::scaleVector(direction, -expectedAcceleration)));
        requireSimulationNear(failures,
                              std::format("hollow shell exterior acceleration at {} R", radiusMultiplier).c_str(),
                              difference, 0.0, 5.0e-3 * expectedAcceleration, "m/s^2");
        requireSimulationNear(
            failures, std::format("hollow shell exterior potential at {} R", radiusMultiplier).c_str(),
            exteriorSample.potentialJoulesPerKilogram, expectedPotential, 5.0e-3 * std::abs(expectedPotential), "J/kg");
    }

    const auto mechanics = gravity::gravityMechanics(shellField);
    requireSimulationCondition(failures, mechanics.has_value() && mechanics->volumes.size() == shellCells.size(),
                               "Barnes-Hut mechanics succeeds for 642-cell shell");
    requireSimulationCondition(failures, mechanics->potentialEnergyJoules < 0.0,
                               "Barnes-Hut shell binding energy is negative");
}

} // namespace

int runGravityTreeTests() {
    int failures = 0;
    checkHollowVoronoiShellTheorem(failures);
    return failures;
}

} // namespace derivean::simulation::test
