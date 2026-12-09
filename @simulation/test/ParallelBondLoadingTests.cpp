#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runParallelBondLoadingTests() {
    using namespace parallelBrittleBonds;
    constexpr ParallelBondLoading stableDriver{3.0, {1.0, 0.5}, {1.0, 1.0}};
    const auto initial = evaluateParallelBondLoading(std::nullopt, stableDriver, 0.0, 0.0);
    const double firstThreshold = std::sqrt(3.5);
    const double lastThreshold = std::sqrt(14.0 / 3.0);
    const auto held = evaluateParallelBondLoading(initial, stableDriver, firstThreshold - 1e-8, firstThreshold - 1e-8);
    const auto redistributed = evaluateParallelBondLoading(held, stableDriver, firstThreshold + 1e-8, firstThreshold + 1e-8);
    const auto unloaded = evaluateParallelBondLoading(redistributed, stableDriver, 0.0, 3.0);
    const auto released = evaluateParallelBondLoading(redistributed, stableDriver, 3.0, 3.0);
    const auto oneJump = evaluateParallelBondLoading(initial, stableDriver, 3.0, 3.0);
    const auto near = [](double actual, double expected, double tolerance = 1e-12) {
        return std::abs(actual - expected) < tolerance;
    };
    const bool transfersLoad = !held.failureAgeSeconds[0] && !held.failureAgeSeconds[1] &&
        near(redistributed.failureAgeSeconds[0].value_or(-1.0), firstThreshold) && !redistributed.failureAgeSeconds[1] &&
        redistributed.supportForceNewtons[0] == 0.0 &&
        near(redistributed.supportForceNewtons[1] / held.supportForceNewtons[1], 9.0 / 7.0, 1e-7) &&
        near(held.elasticEnergyJoules - redistributed.elasticEnergyJoules, 1.0, 1e-7) &&
        redistributed.fractureWorkJoules == 1.0 && unloaded.failureAgeSeconds == redistributed.failureAgeSeconds;
    const bool replayMatches = near(released.failureAgeSeconds[1].value_or(-1.0), lastThreshold) &&
        near(released.failureAgeSeconds[0].value_or(-1.0), oneJump.failureAgeSeconds[0].value_or(-2.0)) &&
        near(released.failureAgeSeconds[1].value_or(-1.0), oneJump.failureAgeSeconds[1].value_or(-2.0)) &&
        released.fractureWorkJoules == 2.0 && released.elasticEnergyJoules == 0.0 && released.releasedMechanicalEnergyJoules == 0.0;

    constexpr ParallelBondLoading compliantDriver{1.0, {1.0, 0.5}, {1.0, 1.0}};
    const auto cascade = evaluateParallelBondLoading(initial, compliantDriver, 3.0, 3.0);
    const bool immediateCascade = near(cascade.failureAgeSeconds[0].value_or(-1.0), std::sqrt(7.5)) &&
        cascade.failureAgeSeconds[1] == cascade.failureAgeSeconds[0] &&
        cascade.fractureWorkJoules == 2.0 && near(cascade.releasedMechanicalEnergyJoules, 0.25);
    const auto sampled = sampleIntactParallelBondLoading(stableDriver, 3.0, 3.0);
    const bool samplesWithoutFailure = !sampled.failureAgeSeconds[0] && !sampled.failureAgeSeconds[1] &&
        near(sampled.supportForceNewtons[0], 2.0) && near(sampled.supportForceNewtons[1], 1.0) &&
        sampled.fractureWorkJoules == 0.0 && near(sampled.elasticEnergyJoules, 4.5);
    // 2 N in the first intact support requires 3 m of total displacement.
    // Energy alone would open it sooner, so the extra released work is 9 / 3.5 - 1 J.
    constexpr ParallelBondLoading strengthGatedDriver{3.0, {1.0, 0.5}, {1.0, 1.0}, {2.0, 2.0}};
    const auto belowStrength = evaluateParallelBondLoading(initial, strengthGatedDriver, 2.9, 2.9);
    const auto atStrength = evaluateParallelBondLoading(belowStrength, strengthGatedDriver, 3.0, 3.0);
    const bool requiresEnergyAndStrength = !belowStrength.failureAgeSeconds[0] &&
        atStrength.failureAgeSeconds[0] == 3.0 && !atStrength.failureAgeSeconds[1] &&
        atStrength.fractureWorkJoules == 1.0 && near(atStrength.releasedMechanicalEnergyJoules, 9.0 / 3.5 - 1.0);
    std::printf("[parallel-bonds] redistribution=%d replay=%d cascade=%d strength=%d\n",
        transfersLoad, replayMatches, immediateCascade, requiresEnergyAndStrength);
    return transfersLoad && replayMatches && immediateCascade && samplesWithoutFailure && requiresEnergyAndStrength ? 0 : 1;
}

} // namespace derivean::simulation::test
