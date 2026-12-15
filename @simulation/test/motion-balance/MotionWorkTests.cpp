#include "SimulationTestSupport.hpp"
#include "matter/fn/EndpointSum.hpp"
#include "motion-balance/fn/AccumulateMotionWork.hpp"
#include "motion-graph/fn/RecordMotion.hpp"
#include "planet-motion-stage/fn/AdvanceMotionStage.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {
using motion::MotionWork;
using world::Vector3Double;

bool equalWork(const MotionWork& first, const MotionWork& second) {
    const auto bits = [](double value) {
        return std::bit_cast<std::uint64_t>(value);
    };
    const auto same = [&](Vector3Double left, Vector3Double right) {
        return bits(left.coordinateX) == bits(right.coordinateX) && bits(left.coordinateY) == bits(right.coordinateY) &&
               bits(left.coordinateZ) == bits(right.coordinateZ);
    };
    return bits(first.pressureWorkJoules) == bits(second.pressureWorkJoules) &&
           bits(first.gravityWorkJoules) == bits(second.gravityWorkJoules) &&
           same(first.pressureImpulseKilogramMetersPerSecond, second.pressureImpulseKilogramMetersPerSecond) &&
           same(first.gravityImpulseKilogramMetersPerSecond, second.gravityImpulseKilogramMetersPerSecond) &&
           same(first.gravityLoadImpulseKilogramMetersPerSecond, second.gravityLoadImpulseKilogramMetersPerSecond);
}

void checkInvalidLoad(int& failures, const motion::MotionTrial& trial) {
    auto altered = std::make_shared<motion::MotionStepTrial>(*trial.step);
    auto& load = altered->work[0].gravityLoadImpulseKilogramMetersPerSecond;
    const auto& start = trial.source->gravity.mechanics;
    const auto check = [&] {
        return motion::checkMotionBalance(start, altered->end.gravity.mechanics, 1. / 512, altered->work);
    };
    load = {};
    const auto missing = check();
    requireSimulationCondition(failures, !missing && missing.error().reason.contains("gravity load impulse"),
                               "a projected impulse cannot replace a missing S05 load");
    load.coordinateY = std::numeric_limits<double>::infinity();
    const auto invalid = check();
    requireSimulationCondition(failures, !invalid && invalid.error().point == 0,
                               "reject infinite gravity load at owner zero");
}

void checkHistoryRetry(int& failures, const motion::MotionHistory& previous, const time::PhysicalInterval& root,
                       const gravity::GravityMechanics& start, const motion::MotionTrial& trial) {
    auto history = previous;
    auto altered = std::make_shared<motion::MotionStepTrial>(*trial.step);
    const bool closing = previous.coveredSeconds + trial.physical.durationSeconds == root.durationSeconds;
    if (closing) {
        altered->end.gravity.mechanics.potentialEnergyJoules *= 2;
    } else {
        altered->work.back().gravityLoadImpulseKilogramMetersPerSecond.coordinateY =
            std::numeric_limits<double>::infinity();
    }
    const auto rejected = motion::recordMotion(history, root, start, {trial.source, trial.physical, altered});
    const auto& report = history.report;
    const auto& prior = previous.report;
    const auto label = std::format("after {} drifts, rejected trial left {} s and {} work rows", prior.substeps,
                                   history.coveredSeconds.str(), report.work.size());
    requireSimulationCondition(
        failures, !rejected && rejected.error().contains(closing ? "potential energy" : "point 1"), label.c_str());
    requireSimulationCondition(failures,
                               history.coveredSeconds == previous.coveredSeconds && report.substeps == prior.substeps &&
                                   report.elapsedSeconds == prior.elapsedSeconds &&
                                   report.shortestSubstepSeconds == prior.shortestSubstepSeconds &&
                                   report.longestSubstepSeconds == prior.longestSubstepSeconds &&
                                   report.maximumRelativeError == prior.maximumRelativeError &&
                                   report.acceleration.empty() &&
                                   std::ranges::equal(report.work, prior.work, equalWork) &&
                                   std::ranges::equal(history.roundoff, previous.roundoff, equalWork),
                               label.c_str());
    const auto retry = motion::recordMotion(history, root, start, trial);
    requireSimulationCondition(failures,
                               retry && report.substeps == prior.substeps + 1 &&
                                   history.coveredSeconds == previous.coveredSeconds + trial.physical.durationSeconds,
                               retry ? "record the same interval after a failed trial" : retry.error().c_str());
}

void checkIntegrationLimit(int& failures, const motion::MotionStage& start, double seconds,
                           const motion::MotionStepTrial& accepted) {
    const auto attempt = [&](double limit) {
        return motion::advanceMotionStage(start, 1, seconds, motion::recoverMotionMaterial, {},
                                          {.maximumRelativeError = limit});
    };
    // Hold the drift fixed so a different exchange cannot explain a change of allowance.
    const auto tighter = attempt(motion::MotionLimits{}.maximumRelativeError / 2);
    const auto& balance = accepted.balance;
    const auto expected = 0.001 * balance.energyExchangeJoules;
    requireSimulationCondition(
        failures,
        tighter && balance.energyExchangeJoules > 0 &&
            tighter->balance.energyExchangeJoules == balance.energyExchangeJoules &&
            tighter->balance.energyAllowanceJoules == expected && balance.energyAllowanceJoules == expected,
        std::format("iron drift {} s, expected {} J allowance at both integration limits, got {} J and {}", seconds,
                    expected, balance.energyAllowanceJoules,
                    tighter ? std::format("{} J", tighter->balance.energyAllowanceJoules) : tighter.error().reason)
            .c_str());
    const auto retry = attempt(accepted.relativeError / 2);
    requireSimulationCondition(
        failures,
        !retry && retry.error().retrySeconds == seconds / 2 && retry.error().reason.contains("exceeds error limit"),
        std::format("halving the measured indicator {} should request a {} s retry, got {}", accepted.relativeError,
                    seconds / 2, retry ? "accepted" : retry.error().reason)
            .c_str());
}

void checkCancellation(int& failures) {
    MotionWork sum;
    MotionWork remainder;
    for (double load : {0x1p82, 0.75, 0.75, 0.75, 0.75, -0x1p82}) {
        MotionWork work;
        work.gravityLoadImpulseKilogramMetersPerSecond = {load, -load, load};
        requireSimulationCondition(failures, motion::detail::accumulateMotionWork(sum, remainder, work, load < 0),
                                   "accumulate a finite gravity load");
    }
    requireSimulationCondition(failures, sum.gravityLoadImpulseKilogramMetersPerSecond == Vector3Double{3, -3, 3},
                               "recover four 0.75 kg m/s contributions between opposing 2^82 kg m/s loads");
}
} // namespace

void checkRepeatedMotionWork(int& failures, const world::MatterView& start) {
    checkCancellation(failures);
    constexpr double seconds = 1. / 512;
    const auto run = [&] {
        return motion::advanceMotion(start, 1, 4 * seconds, motion::recoverMotionMaterial, {},
                                     {.maximumSubstepSeconds = seconds, .maximumSubsteps = 4});
    };
    const auto direct = run();
    const auto repeated = run();
    requireSimulationCondition(failures,
                               direct && repeated && direct->report.substeps == 4 && repeated->report.substeps == 4,
                               "advance four 1/512 s iron drifts twice");
    if (!direct || !repeated) {
        return;
    }
    const auto opening =
        std::make_shared<motion::MotionStage>(motion::evaluateStage(start, motion::recoverMotionMaterial, {}).value());
    const time::PhysicalInterval root{0, time::ExactSeconds{1} / 128};
    std::shared_ptr<const motion::MotionStage> source = opening;
    motion::MotionHistory history;
    std::array<world::EndpointSum, 2> reference{};
    for (unsigned index = 0; index < 4; ++index) {
        const auto half = motion::displaceMatter(*source, source->mesh.velocities, seconds / 2).value();
        const auto middle = motion::predictMiddle(*source, 1, seconds, half, motion::recoverMotionMaterial, {}).value();
        const auto step = std::make_shared<motion::MotionStepTrial>(
            motion::advanceMotionStage(*source, 1, seconds, motion::recoverMotionMaterial, {}, {}).value());
        for (std::size_t owner = 0; owner < reference.size(); ++owner) {
            const auto impulse = scaleVector(middle.gravity.mechanics.volumes.at(owner).forceNewtons, seconds);
            const auto& work = step->work.at(owner);
            requireSimulationCondition(failures,
                                       impulse == work.gravityLoadImpulseKilogramMetersPerSecond &&
                                           impulse != work.gravityImpulseKilogramMetersPerSecond,
                                       "retain the distinct midpoint S05 load");
            world::accumulate(reference[owner], impulse.coordinateX);
        }
        const motion::MotionTrial trial{source, {time::ExactSeconds{index} / 512, time::ExactSeconds{1} / 512}, step};
        if (index == 0) {
            checkIntegrationLimit(failures, *source, seconds, *step);
            checkInvalidLoad(failures, trial);
        }
        checkHistoryRetry(failures, history, root, opening->gravity.mechanics, trial);
        const auto recorded = motion::recordMotion(history, root, opening->gravity.mechanics, trial);
        requireSimulationCondition(failures, recorded.has_value(),
                                   recorded ? "record iron drift" : recorded.error().c_str());
        if (!recorded) {
            return;
        }
        source = std::shared_ptr<const motion::MotionStage>(step, &step->end);
    }

    for (std::size_t owner = 0; owner < reference.size(); ++owner) {
        const auto& work = direct->report.work.at(owner);
        requireSimulationCondition(
            failures,
            work.gravityLoadImpulseKilogramMetersPerSecond.coordinateX == world::combined(reference[owner]) &&
                equalWork(work, history.report.work.at(owner)) && equalWork(work, repeated->report.work.at(owner)),
            "four S05 loads sum exactly along X and all receipts match bitwise in both paths and on repetition");
    }
    const auto& balance = history.report.balance;
    requireSimulationCondition(
        failures,
        history.report.substeps == 4 && history.coveredSeconds == root.durationSeconds &&
            balance.energyExchangeJoules == direct->report.balance.energyExchangeJoules &&
            balance.energyResidualJoules == direct->report.balance.energyResidualJoules,
        "the S03 and direct work histories give the same four-drift exchange and energy residual");
}
} // namespace derivean::simulation::test
