#include "MotionFixtures.hpp"
#include "SimulationTestSupport.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <format>
#include <limits>

namespace derivean::simulation::test {
void checkRepeatedMotionWork(int& failures, const world::MatterView& start);

namespace {
using namespace motionFixtures;
constexpr double lighterKilograms = 0x1p73;
constexpr double heavierKilograms = 0x1p74;
constexpr std::array speeds{0., 8192., -8192.};

void checkMomentumStorage(int& failures, double speed, double impulse, double expectedExcess) {
    constexpr double seconds = 0x1p-13;
    auto owners = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0})};
    constexpr std::array masses{lighterKilograms, heavierKilograms};
    for (std::size_t point = 0; point < owners.size(); ++point) {
        auto& owner = owners[point];
        owner.components = {{7, masses[point]}};
        owner.internalEnergyJoules = masses[point] * 0x1p20;
        owner.momentumKilogramMetersPerSecond.coordinateX = masses[point] * speed;
        for (auto& corner : owner.extent.cornersMeters) {
            corner = world::scaleVector(corner, 0x1p21);
        }
    }
    const auto start = endpoint(owners);
    std::array<motion::MotionWork, 2> work{};
    double excess = 0;
    for (std::size_t point = 0; point < owners.size(); ++point) {
        auto& owner = owners[point];
        for (auto& corner : owner.extent.cornersMeters) {
            corner.coordinateX += speed * seconds;
        }
        const double change = point == 0 ? -impulse : impulse;
        const double heat = -(change * change) / (2 * masses[point]);
        owner.internalEnergyJoules += heat;
        owner.momentumKilogramMetersPerSecond.coordinateX += change;
        excess += owner.momentumKilogramMetersPerSecond.coordinateX - masses[point] * speed;
        work[point] = {heat, 0, {change, 0, 0}, {}};
    }
    const auto input = std::format("mass ratio 1:2, speed {} m/s, impulses ±{} kg m/s", speed, impulse);
    requireSimulationCondition(failures, excess == expectedExcess,
                               std::format("{} total change {} vs {} kg m/s", input, excess, expectedExcess).c_str());
    const auto end = endpoint(owners);
    const auto result = motion::checkMotionBalance(start, end, seconds, work);
    if (expectedExcess == 0) {
        requireSimulationCondition(
            failures, result && result->momentumResidualKilogramMetersPerSecond == Vector3Double{}, input.c_str());
        if (result) {
            const double expected = 0.75 * (impulse * impulse) / lighterKilograms;
            requireSimulationNear(failures, input.c_str(), result->kineticEnergyChangeJoules, expected,
                                  2 * std::numeric_limits<double>::epsilon() * expected, "J");
        }
        return;
    }
    // The excess changes the stored kinetic energy by V deltaP plus the small recoil
    // of the second owner. A center-of-mass subtraction alone would hide this change.
    const auto stored = motion::integrateMotion(*end.field->fields, start.field->fields.get());
    const double received = impulse + expectedExcess;
    const double expected = speed * expectedExcess + impulse * impulse / (2 * lighterKilograms) +
                            received * received / (2 * heavierKilograms);
    requireSimulationCondition(failures, stored && !result && result.error().reason.contains("kinetic energy"),
                               input.c_str());
    if (stored) {
        requireSimulationNear(failures, input.c_str(), stored->kineticEnergyJoules, expected,
                              4 * std::numeric_limits<double>::epsilon() * std::abs(speed * expectedExcess), "J");
    }
}

void checkParallelIron(int& failures) {
    // At 32.7 GPa and 2700 K both owners have the same density. Reflect and stretch
    // only the axial edge across the common face, doubling mass and volume together.
    constexpr double edgeMeters = 1884932.4577206299;
    constexpr double internalJoules = 1.8233340397708866e28;
    auto first = simplex();
    for (auto& corner : first.extent.cornersMeters) {
        corner = world::scaleVector(corner, edgeMeters);
    }
    first.components = {{thermodynamics::ironComponent, lighterKilograms}};
    first.internalEnergyJoules = internalJoules;
    auto second = first;
    second.extent.cornersMeters[1].coordinateX = -2 * edgeMeters;
    second.components.front().kilograms = heavierKilograms;
    second.internalEnergyJoules = 2 * internalJoules;
    const auto layout = motion::motionLayout(std::array{first.extent, second.extent});
    requireSimulationCondition(failures, layout.has_value(), "index two unequal iron volumes");
    if (!layout) {
        return;
    }
    constexpr double durationSeconds = 1. / 128;
    motion::MotionBalance reference{};
    for (double speed : speeds) {
        first.momentumKilogramMetersPerSecond.coordinateX = speed * lighterKilograms;
        second.momentumKilogramMetersPerSecond.coordinateX = speed * heavierKilograms;
        const auto start = world::makeMatterView(std::array{first, second}, 0, *layout);
        requireSimulationCondition(failures, start.has_value(), "share initial velocity on the iron interface");
        if (!start) {
            return;
        }
        if (speed == 8192.) {
            checkRepeatedMotionWork(failures, *start);
        }
        // At 20 microseconds the binding energy discrepancy exceeds the actual exchange
        // limit at rest. Opposing translational powers must not mask that loss.
        const auto shortStep =
            motion::advanceMotion(*start, 1, 20.e-6, motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
        requireSimulationCondition(
            failures,
            !shortStep && (shortStep.error().reason.contains("potential energy") ||
                           shortStep.error().reason.contains("kinetic energy")),
            std::format("unresolved iron work at {} m/s normal to interface over 20 microseconds", speed).c_str());
        const auto step = motion::advanceMotion(*start, 1, durationSeconds, motion::recoverMotionMaterial, {},
                                                {.maximumSubsteps = 1});
        const auto label = std::format("iron, mass ratio 1:2, speed {} m/s normal to interface over 1/128 s", speed);
        if (!step) {
            requireSimulationCondition(failures, false, (label + " failed with " + step.error().reason).c_str());
            return;
        }
        const auto& balance = step->report.balance;
        const auto& work = step->report.work;
        requireSimulationCondition(failures,
                                   work[0].pressureImpulseKilogramMetersPerSecond.coordinateX > 0 &&
                                       work[1].pressureImpulseKilogramMetersPerSecond.coordinateX < 0 &&
                                       work[0].pressureWorkJoules < 0 && work[1].pressureWorkJoules < 0,
                                   label.c_str());
        if (speed == 0) {
            reference = balance;
            continue;
        }
        // World-frame owner work must include translation. The signed system gain
        // is invariant to within the same exchange budget used at rest.
        requireSimulationCondition(
            failures, speed * work[0].gravityWorkJoules < 0 && speed * work[1].gravityWorkJoules > 0, label.c_str());
        requireSimulationNear(failures, label.c_str(), balance.kineticEnergyChangeJoules,
                              reference.kineticEnergyChangeJoules, reference.energyAllowanceJoules, "J");
        requireSimulationNear(failures, label.c_str(), balance.internalEnergyChangeJoules,
                              reference.internalEnergyChangeJoules, reference.energyAllowanceJoules, "J");
        requireSimulationNear(failures, label.c_str(), balance.potentialEnergyChangeJoules,
                              reference.potentialEnergyChangeJoules, reference.energyAllowanceJoules, "J");
    }
}

void checkSharedNodes(int& failures) {
    for (std::size_t common : {1, 2, 3}) {
        auto other = simplex();
        for (std::size_t corner = common; corner < 4; ++corner) {
            auto& position = other.extent.cornersMeters[corner];
            position = world::scaleVector(position, -1);
        }
        const auto mesh = motion::connectMotion(*inventory(std::array{simplex(), other}));
        requireSimulationCondition(failures, mesh.has_value(), "connect two incident tetrahedra");
        if (!mesh) {
            continue;
        }
        const auto shared = std::ranges::count_if(mesh->nodes[0], [&](std::size_t node) {
            return std::ranges::contains(mesh->nodes[1], node);
        });
        const auto faces = std::ranges::count(mesh->neighbors[0], std::optional<std::size_t>{1});
        const auto label = std::format("{} common corners, {} shared nodes and {} shared faces", common, shared, faces);
        requireSimulationCondition(failures,
                                   common == 3 ? shared == 3 && faces == 1 && mesh->nodeCount == 5
                                               : shared == 0 && faces == 0 && mesh->nodeCount == 8,
                                   label.c_str());
    }
}
} // namespace

int runAsymmetricMotionChecks() {
    int failures = 0;
    for (double speed : speeds) {
        // At +8192 m/s, adding to 2^87 has spacing 2^35. The adjacent ties round in opposite directions.
        for (double multiple : {1., 2., 3., 4.}) {
            const double excess = speed > 0 && multiple == 1 ? -0x1p34 : speed > 0 && multiple == 3 ? 0x1p34 : 0.;
            checkMomentumStorage(failures, speed, 0x1p60 + multiple * 0x1p34, excess);
        }
    }
    checkParallelIron(failures);
    checkSharedNodes(failures);
    return failures;
}
} // namespace derivean::simulation::test
