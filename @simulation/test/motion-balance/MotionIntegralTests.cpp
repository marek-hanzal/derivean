#include "MotionFixtures.hpp"
#include "SimulationTestSupport.hpp"
#include "motion-balance-integral/fn/MeasureOwnerMotion.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include <cmath>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace motionFixtures;
constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();

void checkAffineSpin(int& failures) {
    const Vector3Double anchor{6'371'000, -2'000'000, 32};
    const Vector3Double center = world::addVectors(anchor, {0.25, 0.25, 0.25});
    auto owner = simplex(anchor);
    rotate(owner, 2);
    const auto rotating = inventory(std::array{owner});
    const auto spin = motion::integrateMotion(*rotating, nullptr, center);
    requireSimulationCondition(failures, spin.has_value(), "read the affine rotation of 40 kg");
    if (spin) {
        // Unit simplex, central E[x²] = 3/80, E[xy] = -1/80. Izz = 3, Ixz = Iyz = 1/2 kg m².
        const auto angular = spin->angularMomentumKilogramSquareMetersPerSecond;
        requireSimulationNear(failures, "2 rad/s rotation", spin->kineticEnergyJoules, 6, 6 * tolerance, "J");
        requireSimulationNear(failures, "2 rad/s rotation about Z, angular X", angular.coordinateX, 1, tolerance,
                              "kg m²/s");
        requireSimulationNear(failures, "2 rad/s rotation about Z, angular Y", angular.coordinateY, 1, tolerance,
                              "kg m²/s");
        requireSimulationNear(failures, "2 rad/s rotation about Z, angular Z", angular.coordinateZ, 6, 6 * tolerance,
                              "kg m²/s");
    }
    owner.momentumKilogramMetersPerSecond = {0, 0x1p60, 0};
    const auto boostedSpin = inventory(std::array{owner});
    owner.fieldGradients.clear();
    const auto boost = inventory(std::array{owner});
    const auto change = motion::integrateMotion(*boostedSpin, boost.get());
    requireSimulationCondition(failures,
                               change && change->kineticEnergyJoules == 6 &&
                                   change->angularMomentumKilogramSquareMetersPerSecond == Vector3Double{1, 1, 6},
                               "a common 2^60 kg m/s boost must preserve the 6 J and (1,1,6) kg m²/s spin changes");
}

void checkReciprocalDensity(int& failures) {
    auto owner = simplex({}, {1, 0, 0});
    owner.components = {{7, 1.25}};
    owner.fieldGradients = {{MaterialFieldQuantity::componentMass, 7, {6, 0, 0}}};
    const auto fields = inventory(std::array{owner});
    const auto motionIntegral = motion::integrateMotion(*fields);
    const auto moments = motion::detail::measureOwnerMotion(*fields, 0);
    requireSimulationCondition(failures, motionIntegral && moments,
                               "integrate affine density and uniform momentum density");
    if (motionIntegral && moments) {
        // rho=6(1+x), momentum density=6 along X, area at x is (1-x)²/2.
        const double kinetic = 1.5 * (4 * std::log(2.0) - 2.5);
        requireSimulationNear(failures, "reciprocal affine density", motionIntegral->kineticEnergyJoules, kinetic,
                              tolerance, "J");
        requireSimulationCondition(
            failures, motionIntegral->angularMomentumKilogramSquareMetersPerSecond == Vector3Double{0, 0.25, -0.25},
            "constant momentum remains centered at the geometric centroid");
        requireSimulationNear(failures, "X offset of first mass moment",
                              moments->massMomentAboutCentroidKilogramMeters.coordinateX, 3.0 / 80, tolerance, "kg m");
        requireSimulationNear(failures, "Y offset of first mass moment",
                              moments->massMomentAboutCentroidKilogramMeters.coordinateY, -1.0 / 80, tolerance, "kg m");
    }
}

void checkThinShear(int& failures) {
    auto owner = simplex();
    constexpr double height = 0x1p-38;
    owner.extent.cornersMeters = {Vector3Double{}, {1, 1, 1}, {0, 1.1, 1.1}, {2.01, 1.2, 1.2 + height}};
    owner.fieldGradients = {{MaterialFieldQuantity::momentumX, 0, {0, -0x1p44 / height, 0x1p44 / height}}};
    const auto result = motion::integrateMotion(*inventory(std::array{owner}));
    requireSimulationCondition(failures, result.has_value(), "resolve shear in a nearly coplanar valid S01 volume");
    if (result) {
        // (z-y)/height is the last barycentric coordinate. Its variance is 3/80.
        const double amplitude = 0x1p44 * height * 1.1 / 6;
        const double kinetic = (3.0 / 80) * amplitude * amplitude / (2 * 40);
        requireSimulationNear(failures, "shear at 2^-38 m thickness", result->kineticEnergyJoules, kinetic,
                              tolerance * kinetic, "J");
    }
}

void checkRepartition(int& failures) {
    const auto background = simplex({2, 0, 0}, {0, 0x1p64, 0});
    const auto opening = inventory(std::array{background});
    auto first = background, second = background;
    first.extent.cornersMeters[1].coordinateX = 2.5;
    second.extent.cornersMeters[0].coordinateX = 2.5;
    for (auto* child : {&first, &second}) {
        child->components = {{7, 12}, {19, 8}};
        child->momentumKilogramMetersPerSecond.coordinateY *= 0.5;
    }
    const auto closing = inventory(std::array{second, simplex({}, {0, 40, 0}), first});
    const auto gain = motion::integrateMotion(*closing, opening.get());
    const auto loss = motion::integrateMotion(*opening, closing.get());
    requireSimulationCondition(failures,
                               gain && gain->kineticEnergyJoules == 20 &&
                                   gain->angularMomentumKilogramSquareMetersPerSecond == Vector3Double{-10, 0, 10},
                               "subdivision and reordering preserve a 20 J gain under large background motion");
    requireSimulationCondition(failures,
                               loss && loss->kineticEnergyJoules == -20 &&
                                   loss->angularMomentumKilogramSquareMetersPerSecond == Vector3Double{10, 0, -10},
                               "reversed endpoints give equal opposite changes");
    auto tiny = simplex();
    rotate(tiny, 0x1p-650);
    requireSimulationCondition(failures, !motion::integrateMotion(*inventory(std::array{tiny})),
                               "unrepresentable affine kinetic energy must not become a zero-energy reading");
    auto malformed = *closing;
    malformed.fieldGradientRanges = {{0, 1, 2}};
    requireSimulationCondition(failures, !motion::integrateMotion(malformed), "reject out-of-range field gradients");
}
} // namespace

int runMotionIntegralChecks() {
    int failures = 0;
    checkAffineSpin(failures);
    checkReciprocalDensity(failures);
    checkRepartition(failures);
    checkThinShear(failures);
    return failures;
}
} // namespace derivean::simulation::test
