#include "SharedPostImpactSessionFixture.hpp"
#include "TestParallelExecutor.hpp"
#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

bool verifyMeltCooling() {
    using namespace postImpact;
    constexpr double yearSeconds = 365.25 * 86400.0;
    constexpr double start = 650.0 * yearSeconds;
    constexpr double later = 652.0 * yearSeconds;
    const PostImpactMeltCoolingPlan plan{{start}, coveredMeltControlMassFraction};
    const auto& base = sharedDefaultSeedSessionAt649Years();
    if (!base) {
        return false;
    }
    const auto executor = makeTestParallelExecutor();
    auto sequence = *base;
    auto balanced = *base;
    auto direct = *base;
    sequence.meltCoolingPlan = direct.meltCoolingPlan = plan;
    balanced.meltCoolingPlan = PostImpactMeltCoolingPlan{{start}, 0.0};

    const auto prepared = samplePostImpactPlanetCooling(sequence, start, executor);
    if (!prepared || !prepared->meltCooling) {
        return false;
    }
    const auto& initial = *prepared->meltCooling;

    // Verify exact split-clock checkpoint gating: sampling strictly before start or finish with an identical
    // binary64 scalar projection must not commit the checkpoint early.
    auto splitDeadlineSession = *base;
    splitDeadlineSession.meltCoolingPlan = plan;
    const time::SimulationClock startClock = time::makeSimulationClock(start);
    const time::SimulationClock justBeforeStartClock = time::advanceSimulationClock(startClock, -1.0e-7);
    const time::SimulationClock finishClock = time::advanceSimulationClock(startClock, initial.durationSeconds);
    const time::SimulationClock justBeforeFinishClock = time::advanceSimulationClock(finishClock, -1.0e-7);
    const auto beforeStartSample = samplePostImpactPlanetCooling(splitDeadlineSession, justBeforeStartClock, executor);
    const auto atStartSample = samplePostImpactPlanetCooling(splitDeadlineSession, startClock, executor);
    const auto beforeFinishSample =
        samplePostImpactPlanetCooling(splitDeadlineSession, justBeforeFinishClock, executor);
    const auto atFinishSample = samplePostImpactPlanetCooling(splitDeadlineSession, finishClock, executor);
    const bool splitCheckpointsExact =
        time::toApproximateTotalSeconds(justBeforeStartClock) == time::toApproximateTotalSeconds(startClock) &&
        time::toApproximateTotalSeconds(justBeforeFinishClock) == time::toApproximateTotalSeconds(finishClock) &&
        beforeStartSample && !beforeStartSample->meltCooling && atStartSample && atStartSample->meltCooling &&
        !atStartSample->meltCooling->complete && beforeFinishSample && beforeFinishSample->meltCooling &&
        !beforeFinishSample->meltCooling->complete && atFinishSample && atFinishSample->meltCooling &&
        atFinishSample->meltCooling->complete;
    if (!splitCheckpointsExact) {
        return false;
    }
    if (initial.netMassTowardSecondKilograms >= 0.0 || initial.preparationWorkJoules <= 0.0 ||
        initial.coverGravitationalEnergyJoules <= 0.0 ||
        initial.compressionEnergyJoules >= initial.preparationWorkJoules ||
        initial.coverDisplacementsMeters[0] <= 0.0 || initial.coverDisplacementsMeters[1] >= 0.0 || initial.complete) {
        return false;
    }
    const double midpointAge = start + (initial.finishAgeSeconds - start) / 2.0;
    const auto midway = samplePostImpactPlanetCooling(sequence, midpointAge, executor);
    const auto finish = samplePostImpactPlanetCooling(sequence, initial.finishAgeSeconds, executor);
    const auto next = samplePostImpactPlanetCooling(sequence, later, executor);
    const auto replay = samplePostImpactPlanetCooling(direct, later, executor);
    const auto controlFinish = samplePostImpactPlanetCooling(balanced, initial.finishAgeSeconds, executor);
    const auto control = samplePostImpactPlanetCooling(balanced, later, executor);
    if (!midway || !finish || !next || !replay || !control || !midway->meltCooling || !finish->meltCooling ||
        !next->meltCooling || !replay->meltCooling || !controlFinish || !controlFinish->meltCooling ||
        !control->meltCooling) {
        return false;
    }
    const auto& half = *midway->meltCooling;
    const auto& end = *finish->meltCooling;
    const auto& cooled = *next->meltCooling;
    const double residual = next->storedEnergyLossJoules + next->absorbedEnergyJoules - next->radiatedEnergyJoules;
    const auto mass = [](const auto& reading) {
        return reading.massesKilograms[0] + reading.massesKilograms[1];
    };
    const double storedWork =
        half.kineticEnergyJoules + half.compressionEnergyJoules + half.coverGravitationalEnergyJoules;
    return std::abs(storedWork - initial.preparationWorkJoules) <= 1e-12 * initial.preparationWorkJoules &&
           half.coverDisplacementsMeters[0] > 0.0 &&
           half.coverDisplacementsMeters[0] < initial.coverDisplacementsMeters[0] &&
           end.coverDisplacementsMeters == std::array{0.0, 0.0} &&
           controlFinish->meltCooling->coverDisplacementsMeters == end.coverDisplacementsMeters &&
           initial.netMassTowardSecondKilograms < half.netMassTowardSecondKilograms &&
           half.netMassTowardSecondKilograms < 0.0 && half.massesKilograms != initial.massesKilograms &&
           !half.complete && half.kineticEnergyJoules > 0.0 &&
           std::abs(mass(half) - mass(initial)) < 1e-14 * mass(initial) && end.complete &&
           end.netMassTowardSecondKilograms == 0.0 && end.netEnthalpyTowardSecondJoules != 0.0 &&
           end.massesKilograms == cooled.massesKilograms && end.enthalpiesJoules != cooled.enthalpiesJoules &&
           std::abs(end.unresolvedMechanicalEnergyJoules - end.preparationWorkJoules) <
               1e-12 * end.preparationWorkJoules &&
           end.unresolvedMomentumTowardSecondKilogramMetersPerSecond > 0.0 && cooled == *replay->meltCooling &&
           next->surfaceTemperaturesKelvin == replay->surfaceTemperaturesKelvin &&
           next->storedEnergyLossJoules == replay->storedEnergyLossJoules &&
           next->radiatedEnergyJoules == replay->radiatedEnergyJoules &&
           controlFinish->meltCooling->netEnthalpyTowardSecondJoules == 0.0 &&
           end.enthalpiesJoules != controlFinish->meltCooling->enthalpiesJoules &&
           cooled.enthalpiesJoules != control->meltCooling->enthalpiesJoules &&
           std::abs(residual) < 1e-10 * next->radiatedEnergyJoules;
}

} // namespace

int runPostImpactMeltCoolingTests() {
    const bool coupled = verifyMeltCooling();
    std::printf("[covered melt cooling] changed mass, retained thermal feedback, energy and checkpoint replay=%d\n",
                coupled);
    return coupled ? 0 : 1;
}

} // namespace derivean::simulation::test
