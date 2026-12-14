#include "MotionFixtures.hpp"
#include "SimulationTestSupport.hpp"
#include "matter/fn/EndpointSum.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace motionFixtures;
using motion::MotionWork;

// The common translation moves both centroids by one metre. The two opposite
// impulses add I²/m in total, independently of the speed of the inertial frame.
void checkBoostedWork(int& failures, double mass, double speed, double impulse, double internalJoules) {
    auto owners = std::array{simplex({-2, 0, 0}), simplex({2, 0, 0})};
    const double edgeMeters = mass > 1 ? 0x1p21 : 1;
    for (auto& owner : owners) {
        for (auto& corner : owner.extent.cornersMeters) {
            corner = world::scaleVector(corner, edgeMeters);
        }
        owner.components = {{7, mass}};
        owner.momentumKilogramMetersPerSecond.coordinateX = mass * speed;
        owner.internalEnergyJoules = internalJoules;
    }
    const auto start = endpoint(owners);
    const double gain = impulse * impulse / mass;
    std::array<MotionWork, 2> work{};
    for (std::size_t point = 0; point < owners.size(); ++point) {
        const double change = point == 0 ? -impulse : impulse;
        auto& owner = owners[point];
        for (auto& corner : owner.extent.cornersMeters) {
            corner.coordinateX += 1;
        }
        owner.momentumKilogramMetersPerSecond.coordinateX += change;
        owner.internalEnergyJoules -= 0.5 * gain;
        work[point] = {-0.5 * gain, 0, {change, 0, 0}, {}};
    }
    const auto result = motion::checkMotionBalance(start, endpoint(owners), 1 / speed, work);
    const auto input = std::format("mass {} kg, speed {} m/s, impulses ±{} kg m/s", mass, speed, impulse);
    requireSimulationCondition(failures, result.has_value(), result ? input.c_str() : result.error().reason.c_str());
    if (result) {
        requireSimulationNear(failures, input.c_str(), result->kineticEnergyChangeJoules, gain,
                              std::numeric_limits<double>::epsilon() * gain, "J");
    }

    // Bisect the first owner at its edge midpoint and reverse the ordering.
    auto left = owners.front();
    auto right = left;
    left.extent.cornersMeters[1].coordinateX -= edgeMeters / 2;
    right.extent.cornersMeters[0].coordinateX += edgeMeters / 2;
    for (auto* part : {&left, &right}) {
        part->components.front().kilograms *= 0.5;
        part->momentumKilogramMetersPerSecond.coordinateX *= 0.5;
        part->internalEnergyJoules *= 0.5;
    }
    const auto closing = inventory(std::array{owners.back(), right, left});
    const auto& opening = *start.field->fields;
    const auto forward = motion::integrateMotion(*closing, &opening);
    const auto backward = motion::integrateMotion(opening, closing.get());
    requireSimulationCondition(
        failures, forward && backward && forward->kineticEnergyJoules == gain && backward->kineticEnergyJoules == -gain,
        "signed inventory reduction retains the boosted work across a split and reorder");
}

void checkImpulseScale(int& failures) {
    auto owner = simplex({0, 0, 0}, {1.e26, 0, 0});
    owner.components = {{7, 1.e22}};
    owner.internalEnergyJoules = 0x1p92;
    for (auto& corner : owner.extent.cornersMeters) {
        corner = world::scaleVector(corner, 0x1p21);
    }
    const auto start = endpoint(std::array{owner});
    for (auto& corner : owner.extent.cornersMeters) {
        corner.coordinateX += 1;
    }
    const auto end = endpoint(std::array{owner});
    const auto trial = [&](MotionWork work) {
        return motion::checkMotionBalance(start, end, 1.e-4, std::array{work});
    };
    requireSimulationCondition(failures, trial({}).has_value(), "10 km/s translation with no net force");
    MotionWork pressure;
    pressure.pressureImpulseKilogramMetersPerSecond.coordinateX = 1.e11;
    const auto pushed = trial(pressure);
    requireSimulationCondition(failures, !pushed && pushed.error().reason.contains("pressure impulse"),
                               "a 10^26 kg m/s background cannot hide a 10^11 kg m/s net pressure impulse");
    MotionWork gravity;
    gravity.gravityImpulseKilogramMetersPerSecond.coordinateX = 1.e11;
    const auto attracted = trial(gravity);
    requireSimulationCondition(failures, !attracted && attracted.error().reason.contains("gravity impulse"),
                               "a 10^26 kg m/s background cannot hide a 10^11 kg m/s net gravity impulse");
}

void checkTransverseMotion(int& failures) {
    auto owner = simplex({}, {0x1p30, 0, 0});
    owner.components = {{7, 1}};
    const auto opening = inventory(std::array{owner});
    owner.momentumKilogramMetersPerSecond.coordinateZ = 0x1p-30;
    const auto change = motion::integrateMotion(*inventory(std::array{owner}), opening.get());
    requireSimulationCondition(failures, change && change->kineticEnergyJoules == 0x1p-61,
                               "a transverse 2^-61 J gain survives a 2^59 J common translation");
    for (double speed : {0x1p-600, 0x1p600}) {
        owner.momentumKilogramMetersPerSecond = {speed, 0, 0};
        requireSimulationCondition(failures, !motion::integrateMotion(*inventory(std::array{owner})),
                                   "bulk kinetic energy outside binary64 range must fail");
    }
}

void checkFreeIron(int& failures, const world::MaterialPointInput& first, world::MaterialPointInput second) {
    for (auto& corner : second.extent.cornersMeters) {
        corner.coordinateX -= first.extent.cornersMeters[1].coordinateX;
    }
    const std::array owners{first, second};
    for (std::size_t count : {1, 2}) {
        const auto extents = std::array{first.extent, second.extent};
        const auto layout = motion::motionLayout(std::span(extents).first(count));
        requireSimulationCondition(failures, layout.has_value(), "index free iron volumes");
        if (!layout) {
            continue;
        }
        const auto start = world::makeMatterView(std::span(owners).first(count), 0, *layout);
        requireSimulationCondition(failures, start.has_value(), "store free iron volumes");
        if (!start) {
            continue;
        }
        const auto step =
            motion::advanceMotion(*start, 1, 0.01, motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
        if (!step) {
            requireSimulationCondition(failures, false, step.error().reason.c_str());
            continue;
        }
        for (std::size_t point = 0; point < count; ++point) {
            const auto& work = step->report.work.at(point);
            requireSimulationCondition(failures,
                                       work.pressureImpulseKilogramMetersPerSecond == Vector3Double{} &&
                                           work.pressureWorkJoules < 0 && work.gravityWorkJoules != 0,
                                       "free iron expands against self-gravity without a resultant pressure impulse");
            const auto impulse = work.gravityImpulseKilogramMetersPerSecond;
            requireSimulationCondition(failures,
                                       count == 1 ? impulse == Vector3Double{}
                                                  : (point == 0 ? impulse.coordinateX < 0 : impulse.coordinateX > 0),
                                       "only the distant owner attracts the whole iron volume");
        }
    }
}

void checkTranslatingIron(int& failures) {
    // Freeze the S04 fixture fields at 32.7 GPa, 2700 K before changing the inertial frame.
    // The pair shares the entire face at X = 0. See docs/motion-balance.md.
    constexpr double massKilograms = 1.e22;
    constexpr double internalJoules = 1.9305300069202796e28;
    constexpr double edgeMeters = 1921170.4515293043;
    constexpr double durationSeconds = 75.e-6;
    auto first = simplex();
    first.components = {{thermodynamics::ironComponent, massKilograms}};
    first.internalEnergyJoules = internalJoules;
    for (auto& corner : first.extent.cornersMeters) {
        corner = world::scaleVector(corner, edgeMeters);
    }
    auto second = first;
    second.extent.cornersMeters[1].coordinateX = -edgeMeters;
    const auto layout = motion::motionLayout(std::array{first.extent, second.extent});
    requireSimulationCondition(failures, layout.has_value(), "index the shared face of the iron pair");
    if (!layout) {
        return;
    }
    motion::MotionLimits limits;
    limits.maximumSubsteps = 1;
    for (double speed : {0., 10000.}) {
        first.momentumKilogramMetersPerSecond.coordinateZ = massKilograms * speed;
        second.momentumKilogramMetersPerSecond = first.momentumKilogramMetersPerSecond;
        checkFreeIron(failures, first, second);
        const auto start = world::makeMatterView(std::array{first, second}, 0, *layout);
        requireSimulationCondition(failures, start.has_value(), "store two comoving liquid iron volumes");
        if (!start) {
            continue;
        }
        const auto step = motion::advanceMotion(*start, 1, durationSeconds, motion::recoverMotionMaterial, {}, limits);
        const auto label = std::format("two iron volumes at {} m/s over 75 microseconds", speed);
        if (!step) {
            requireSimulationCondition(failures, false, (label + " failed with " + step.error().reason).c_str());
            continue;
        }
        const auto& balance = step->report.balance;
        requireSimulationCondition(
            failures,
            step->report.elapsedSeconds == durationSeconds && balance.internalEnergyChangeJoules < 0 &&
                balance.kineticEnergyChangeJoules > 0 && balance.potentialEnergyChangeJoules > 0 &&
                std::abs(balance.energyResidualJoules) <= balance.energyAllowanceJoules,
            label.c_str());
    }
}

void checkNonfiniteSum(int& failures) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (double invalid : {infinity, -infinity, std::numeric_limits<double>::quiet_NaN()}) {
        world::EndpointSum total;
        world::accumulate(total, invalid);
        world::accumulate(total, -invalid);
        world::accumulate(total, 1.);
        requireSimulationCondition(failures, !std::isfinite(world::combined(total)),
                                   "nonfinite inputs cannot cancel into a finite endpoint reading");
    }
}
} // namespace

int runBoostedMotionChecks() {
    int failures = 0;
    checkBoostedWork(failures, 1, 0x1p30, 1, 100);
    checkBoostedWork(failures, 0x1p73, 10000, 0x1p58, 0x1p92);
    checkBoostedWork(failures, 1.e22, 10000, 0x1p56, 0x1p76);
    checkImpulseScale(failures);
    checkTransverseMotion(failures);
    checkTranslatingIron(failures);
    checkNonfiniteSum(failures);
    return failures;
}
} // namespace derivean::simulation::test
