#include "MotionFixtures.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include <limits>
#include <string_view>

namespace derivean::simulation::test {
int runMotionIntegralChecks();
int runMotionDomainChecks();
int runBoostedMotionChecks();
int runAsymmetricMotionChecks();
void checkGravityReceipts(int& failures);

namespace {
using namespace motionFixtures;
using motion::checkMotionBalance;
using motion::MotionWork;

void checkDrift(int& failures) {
    const auto body = simplex({6'371'000, 32, -40}, {80, -40, 20});
    const auto start = endpoint(std::array{body});
    auto moved = body;
    for (auto& corner : moved.extent.cornersMeters) {
        corner = world::addVectors(corner, {1, -0.5, 0.25});
    }
    const auto end = endpoint(std::array{moved});
    const auto unchanged = checkMotionBalance(start, start, 0, {});
    requireSimulationCondition(failures,
                               unchanged && unchanged->energyAllowanceJoules == 0 &&
                                   unchanged->energyExchangeJoules == 0 && unchanged->energyResidualJoules == 0,
                               "reading at zero duration has no exchange, residual or energy floor");
    const auto drift = checkMotionBalance(start, end, 0.5, std::array{MotionWork{}});
    requireSimulationCondition(failures,
                               drift && drift->centerOfMassResidualMeters == Vector3Double{} &&
                                   drift->angularMomentumResidualKilogramSquareMetersPerSecond == Vector3Double{} &&
                                   drift->momentumResidualKilogramMetersPerSecond == Vector3Double{},
                               "40 kg drifting (1,-0.5,0.25) m in 0.5 s retain all vector balances");
    const auto mistimed = checkMotionBalance(start, end, 0.49, std::array{MotionWork{}});
    requireSimulationCondition(failures,
                               !mistimed && mistimed.error().reason.contains("center of mass") &&
                                   mistimed.error().elapsedSeconds == 0.49,
                               "reject a consistent direction with wrong center travel");
    requireSimulationCondition(failures,
                               !checkMotionBalance(start, end, -1, std::array{MotionWork{}}) &&
                                   !checkMotionBalance(start, end, 0.5, {}),
                               "reject negative duration or missing work over a drift");
    auto incomplete = start;
    incomplete.volumes.clear();
    requireSimulationCondition(failures, !checkMotionBalance(incomplete, end, 0.5, std::array{MotionWork{}}),
                               "require complete endpoint mechanics");
}

void checkCoordinateResolution(int& failures) {
    constexpr double position = 6'371'000;
    const auto body = simplex({position, 0, 0}, {3, 40, 0});
    const auto start = endpoint(std::array{body});
    auto moved = body;
    for (auto& corner : moved.extent.cornersMeters) {
        corner = world::addVectors(corner, {3.0 / 80, 0.5, 0});
    }
    const auto drift = checkMotionBalance(start, endpoint(std::array{moved}), 0.5, std::array{MotionWork{}});
    requireSimulationCondition(failures, drift.has_value(),
                               "rounding the 3/80 m drift at 6371 km is within the represented arm resolution");
    if (drift) {
        const double expected = 40 * ((position + 3.0 / 80) - position) - 1.5;
        requireSimulationNear(failures, "rounded 3/80 m drift retains the signed angular residual",
                              drift->angularMomentumResidualKilogramSquareMetersPerSecond.coordinateZ, expected,
                              4 * std::numeric_limits<double>::epsilon(), "kg m^2/s");
    }
    for (auto& corner : moved.extent.cornersMeters) {
        corner.coordinateX += 4 * 0x1p-30;
    }
    const auto excessive = checkMotionBalance(start, endpoint(std::array{moved}), 0.5, std::array{MotionWork{}});
    requireSimulationCondition(failures, !excessive && excessive.error().reason.contains("angular momentum"),
                               "four additional units of coordinate spacing exceed the angular budget");
}

void checkLocalChanges(int& failures) {
    const auto owners = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0})};
    const auto start = endpoint(owners);
    const std::array<MotionWork, 2> noWork{};
    auto displaced = owners;
    for (auto& corner : displaced[0].extent.cornersMeters) {
        corner.coordinateX += 0.125;
    }
    for (auto& corner : displaced[1].extent.cornersMeters) {
        corner.coordinateX -= 0.125;
    }
    requireSimulationCondition(failures, !checkMotionBalance(start, endpoint(displaced), 0, noWork),
                               "zero-time impact cannot teleport two volumes while preserving their common center");
    auto modified = owners;
    modified[0].components[0].kilograms -= 1;
    modified[0].components[1].kilograms += 1;
    modified[1].components[0].kilograms += 1;
    modified[1].components[1].kilograms -= 1;
    const auto exchanged = checkMotionBalance(start, endpoint(modified), 1, noWork);
    requireSimulationCondition(
        failures, !exchanged && exchanged.error().point == 0 && exchanged.error().reason.contains("component"),
        "reject a hidden 1 kg component swap at the first owner");
    modified = owners;
    modified[0].internalEnergyJoules += 1;
    modified[1].internalEnergyJoules -= 1;
    const auto half = endpoint(modified);
    const auto heat = checkMotionBalance(start, half, 0.5, noWork);
    requireSimulationCondition(
        failures,
        !heat && heat.error().point == 0 && !checkMotionBalance(half, start, 0.5, noWork) &&
            checkMotionBalance(start, start, 1, noWork),
        "both invalid half steps are rejected before opposite 1 J changes can cancel in the full interval");
    auto work = noWork;
    work[0].pressureImpulseKilogramMetersPerSecond.coordinateX = -2;
    work[1].pressureImpulseKilogramMetersPerSecond.coordinateX = 2;
    const auto missed = checkMotionBalance(start, start, 1, work);
    requireSimulationCondition(failures,
                               !missed && missed.error().point == 0 && missed.error().reason.contains("owner momentum"),
                               "reject missing local response to opposite impulses");
    work[0].gravityImpulseKilogramMetersPerSecond.coordinateX = 2;
    work[1] = {};
    const auto hidden = checkMotionBalance(start, start, 1, work);
    requireSimulationCondition(failures, !hidden && hidden.error().reason.contains("pressure impulse"),
                               "gravity cannot mask a nonzero system pressure impulse");
    work[1].pressureWorkJoules = std::numeric_limits<double>::quiet_NaN();
    const auto invalid = checkMotionBalance(start, start, 1, work);
    requireSimulationCondition(failures, !invalid && invalid.error().point == 1, "reject nonfinite work at its owner");
}

void checkAngularMomentum(int& failures) {
    auto body = simplex({6'371'000, 32, -40});
    rotate(body, 2);
    const auto start = endpoint(std::array{body});
    rotate(body, -2);
    const auto reversed = checkMotionBalance(start, endpoint(std::array{body}), 1, std::array{MotionWork{}});
    requireSimulationCondition(failures, !reversed && reversed.error().reason.contains("angular momentum"),
                               "the same 6 J with opposite internal spin violates angular momentum");
    const auto before = endpoint(std::array{simplex({6'371'000, 0, 0})});
    const auto after = endpoint(std::array{simplex({6'371'000, 0, 0}, {1, 0, 0})});
    const auto unforced = checkMotionBalance(before, after, 1, std::array{MotionWork{}});
    requireSimulationCondition(failures, !unforced && unforced.error().reason.contains("momentum"),
                               "reject 1 kg m/s of unaccounted momentum");
}

void checkPressureResolution(int& failures) {
    auto owners = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0})};
    owners[0].internalEnergyJoules = 325;
    owners[1].internalEnergyJoules = 488;
    const auto start = endpoint(owners);
    // Both stocks lie in [256, 512) J. Opposite rounding errors cancel in every signed system sum.
    constexpr double spacingJoules = 0x1p-44;
    const auto transfer = [&](double spacings) {
        auto updated = owners;
        const double change = spacings * spacingJoules;
        updated[0].internalEnergyJoules += change;
        updated[1].internalEnergyJoules -= change;
        std::array<MotionWork, 2> work{};
        work[0].pressureWorkJoules = change;
        work[1].pressureWorkJoules = -change;
        return checkMotionBalance(start, endpoint(updated), 1, work);
    };
    const auto resolved = transfer(1);
    requireSimulationCondition(failures,
                               resolved && resolved->energyExchangeJoules == 2 * spacingJoules &&
                                   resolved->energyResidualJoules == 0,
                               "one spacing of pressure work per owner is representable at 325 and 488 J");
    const auto lost = transfer(0.25);
    requireSimulationCondition(failures, !lost && lost.error().reason.contains("absolute pressure work"),
                               "opposite quarter-spacing pressure works lost on both owners cannot cancel");
    requireSimulationCondition(failures, !transfer(249.75) && transfer(250.25),
                               "opposite quarter-spacing errors straddle the per-thousand limit at 250 spacings");

    const auto combinedOwners = std::array{owners[0], owners[1], simplex({5, 0, 0}), simplex({8, 0, 0})};
    const auto combinedStart = endpoint(combinedOwners);
    const auto mixed = [&](double spacings) {
        auto updated = combinedOwners;
        std::array<MotionWork, 4> work{};
        const std::array transfers{0.25, -0.25, spacings, -spacings};
        for (std::size_t point = 0; point < updated.size(); ++point) {
            work[point].pressureWorkJoules = transfers[point] * spacingJoules;
            updated[point].internalEnergyJoules += work[point].pressureWorkJoules;
        }
        return checkMotionBalance(combinedStart, endpoint(updated), 1, work);
    };
    requireSimulationCondition(failures, !mixed(249) && mixed(250),
                               "two unresolved quarter spacings must fit the measured work of all four owners");
}

// Manufactured accounting boundary, with independent signed changes of all three energies.
// The prescribed potential is test data. These controls do not evaluate the gravitational law.
void checkWork(int& failures) {
    auto bodies = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0}), simplex({8, 0, 0})};
    bodies[2].internalEnergyJoules = 0x1p109;
    const auto start = endpoint(bodies);
    std::array<MotionWork, 3> work{};
    for (std::size_t point = 0; point < 2; ++point) {
        const double direction = point == 0 ? 1 : -1;
        bodies[point].momentumKilogramMetersPerSecond.coordinateX = 40 * direction;
        bodies[point].internalEnergyJoules -= 12;
        const Vector3Double load{16 * direction, 0, 0};
        work[point] = {-12, 8, {24 * direction, 0, 0}, load, load};
    }
    const auto end = endpoint(bodies, -116);
    const auto valid = checkMotionBalance(start, end, 1, work);
    requireSimulationCondition(
        failures,
        valid && valid->internalEnergyChangeJoules == -24 && valid->kineticEnergyChangeJoules == 40 &&
            valid->potentialEnergyChangeJoules == -16 && valid->energyExchangeJoules == 24 &&
            valid->energyResidualJoules == 0,
        "40 J kinetic gain from 24 J pressure and 16 J gravity against unchanged 2^109 J background");
    requireSimulationCondition(failures, valid && valid->energyAllowanceJoules == 0.024,
                               "24 J of exchange permits exactly 0.024 J regardless of the unchanged background");
    const auto wrongField = checkMotionBalance(start, endpoint(bodies, -115), 1, work);
    requireSimulationCondition(failures, !wrongField && wrongField.error().reason.contains("potential energy"),
                               "a 1 J gravity mismatch cannot pass against a large thermal reference");
    work[0].gravityWorkJoules += 1;
    const auto incorrectWork = checkMotionBalance(start, end, 1, work);
    requireSimulationCondition(failures, !incorrectWork && incorrectWork.error().reason.contains("kinetic energy"),
                               "reject inconsistent work even if endpoint energy is conserved");
    work[0].gravityWorkJoules -= 1;
    const auto below = checkMotionBalance(start, endpoint(bodies, -116.015), 1, work);
    const auto above = checkMotionBalance(start, endpoint(bodies, -116.017), 1, work);
    requireSimulationCondition(failures, below && !above,
                               "gravity-work errors of 0.015 and 0.017 J straddle the 0.016 J budget");

    bodies[0].internalEnergyJoules = 0x1p109;
    auto initial = bodies;
    initial[0].momentumKilogramMetersPerSecond = {};
    initial[1].momentumKilogramMetersPerSecond = {};
    initial[1].internalEnergyJoules = 100;
    const auto lost = checkMotionBalance(endpoint(initial), endpoint(bodies, -116), 1, work);
    requireSimulationCondition(failures, !lost,
                               "a 12 J debit lost in a huge owner's thermal stock must not create real kinetic energy");
}
} // namespace

int runMotionBalanceTests() {
    int failures = runMotionIntegralChecks();
    failures += runMotionDomainChecks();
    failures += runBoostedMotionChecks();
    failures += runAsymmetricMotionChecks();
    checkGravityReceipts(failures);
    checkDrift(failures);
    checkCoordinateResolution(failures);
    checkLocalChanges(failures);
    checkAngularMomentum(failures);
    checkPressureResolution(failures);
    checkWork(failures);
    return failures;
}
} // namespace derivean::simulation::test
