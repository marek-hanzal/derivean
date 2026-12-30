#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <cstdio>
#include <memory>
#include <string>

namespace derivean::engine::test {

[[nodiscard]] inline bool checkSurfaceLandingAvailabilityRules(const planetRun::Status& basePausedStatus) {
    using namespace derivean::engine::planetRun;

    const auto fail = [](const char* message) {
        std::fprintf(stderr, "[FAIL] SurfaceLandingAvailabilityTests: %s\n", message);
        return false;
    };

    // 1. Empty / missing snapshot status must stay locked with PlanetUnavailable.
    Status emptyStatus{};
    const auto emptyAvailability = evaluateSurfaceLandingAvailability(emptyStatus);
    if (emptyAvailability.unlocked || emptyAvailability.lockReason != SurfaceLandingLockReason::PlanetUnavailable ||
        surfaceLandingLockReasonKey(emptyAvailability.lockReason) != "planetUnavailable" ||
        formatSurfaceLandingLockedMessage(emptyAvailability).find("No planet") == std::string::npos) {
        return fail("empty status must be locked with PlanetUnavailable");
    }

    if (!basePausedStatus.snapshot || !basePausedStatus.snapshot->sample ||
        basePausedStatus.snapshot->columns() == nullptr) {
        return fail("basePausedStatus requires a committed snapshot");
    }

    const auto makeStatusAtTime = [&](const simulation::time::SampleTime& sampleTime,
                                      PlanetInitializationMode initializationMode, std::uint64_t targetStep,
                                      Phase phase = Phase::paused) {
        Status syntheticStatus = basePausedStatus;
        syntheticStatus.phase = phase;
        syntheticStatus.targetStep = targetStep;
        syntheticStatus.configuration.initializationMode = initializationMode;
        syntheticStatus.configuration.stepCount = sampleTime.stepCount;
        auto sampleCopy = std::make_shared<PlanetSample>(*basePausedStatus.snapshot->sample);
        sampleCopy->time = sampleTime;
        syntheticStatus.snapshot = std::make_shared<Snapshot>(*basePausedStatus.snapshot, std::move(sampleCopy));
        return syntheticStatus;
    };

    // 2. Fresh regular planet at Step 0 / 4568 with targetStep == 0 must stay locked.
    const auto stepZeroBoundary = simulation::time::deepTimeBoundary(0U, 4568U);
    if (!stepZeroBoundary) {
        return fail("failed building step 0 boundary");
    }
    const auto stepZeroStatus = makeStatusAtTime(*stepZeroBoundary, PlanetInitializationMode::DeepTimeFormation, 0U);
    const auto stepZeroAvailability = evaluateSurfaceLandingAvailability(stepZeroStatus);
    if (stepZeroAvailability.unlocked ||
        stepZeroAvailability.lockReason != SurfaceLandingLockReason::DeepTimeGenerationIncomplete ||
        stepZeroAvailability.currentStep != 0U || stepZeroAvailability.finalStepCount != 4568U ||
        formatSurfaceLandingProgressLabel(stepZeroAvailability) != "0.0%" ||
        formatSurfaceLandingLockedMessage(stepZeroAvailability).find("4.568 Gyr") == std::string::npos) {
        return fail("step 0 regular planet must remain locked even when targetStep == 0");
    }

    // 3. Regular planet paused early at a lowered targetStep (150 == targetStep < 4568) must stay locked.
    const auto midRunBoundary = simulation::time::deepTimeBoundary(150U, 4568U);
    if (!midRunBoundary) {
        return fail("failed building step 150 boundary");
    }
    const auto midRunStatus = makeStatusAtTime(*midRunBoundary, PlanetInitializationMode::DeepTimeFormation, 150U);
    const auto midRunAvailability = evaluateSurfaceLandingAvailability(midRunStatus);
    if (midRunAvailability.unlocked ||
        midRunAvailability.lockReason != SurfaceLandingLockReason::DeepTimeGenerationIncomplete ||
        midRunAvailability.currentStep != 150U || formatSurfaceLandingProgressLabel(midRunAvailability) != "3.2%") {
        return fail("early paused regular planet with step == targetStep < stepCount must stay locked");
    }

    // 4. Regular planet in orbital Day Time before 4.568 Gyr must stay locked.
    simulation::time::SampleTime earlyDayTime = *midRunBoundary;
    earlyDayTime.mode = simulation::time::TimeMode::DayTime;
    earlyDayTime.elapsedSeconds = earlyDayTime.elapsedSeconds + simulation::time::ExactSeconds{3600};
    const auto earlyDayTimeStatus = makeStatusAtTime(earlyDayTime, PlanetInitializationMode::DeepTimeFormation, 150U);
    if (evaluateSurfaceLandingAvailability(earlyDayTimeStatus).unlocked) {
        return fail("orbital Day Time before 4.568 Gyr must not unlock 3D landing");
    }

    // 5. Penultimate step (4567 / 4568) must stay locked and never round progress up to 100.0%.
    const auto penultimateBoundary = simulation::time::deepTimeBoundary(4567U, 4568U);
    if (!penultimateBoundary) {
        return fail("failed building step 4567 boundary");
    }
    const auto penultimateStatus =
        makeStatusAtTime(*penultimateBoundary, PlanetInitializationMode::DeepTimeFormation, 4568U, Phase::running);
    const auto penultimateAvailability = evaluateSurfaceLandingAvailability(penultimateStatus);
    if (penultimateAvailability.unlocked || surfaceLandingProgressTenthsPercent(penultimateAvailability) != 999U ||
        formatSurfaceLandingProgressLabel(penultimateAvailability) != "99.9%") {
        return fail("penultimate step 4567/4568 must stay locked at 99.9%");
    }

    // 6. Final step (4568 / 4568 = 4.568 Gyr) unlocks 3D landing immediately in both Deep Time and Day Time.
    const auto finalBoundary = simulation::time::deepTimeBoundary(4568U, 4568U);
    if (!finalBoundary) {
        return fail("failed building step 4568 boundary");
    }
    const auto finalDeepTimeStatus =
        makeStatusAtTime(*finalBoundary, PlanetInitializationMode::DeepTimeFormation, 4568U);
    const auto finalAvailability = evaluateSurfaceLandingAvailability(finalDeepTimeStatus);
    if (!finalAvailability.unlocked || finalAvailability.lockReason != SurfaceLandingLockReason::None ||
        surfaceLandingLockReasonKey(finalAvailability.lockReason) != "none" ||
        !formatSurfaceLandingLockedMessage(finalAvailability).empty() ||
        surfaceLandingProgressTenthsPercent(finalAvailability) != 1000U) {
        return fail("completed 4.568 Gyr Deep Time planet must unlock 3D landing");
    }

    simulation::time::SampleTime finalDayTime = *finalBoundary;
    finalDayTime.mode = simulation::time::TimeMode::DayTime;
    finalDayTime.elapsedSeconds = finalDayTime.elapsedSeconds + simulation::time::ExactSeconds{86400};
    const auto finalDayTimeStatus = makeStatusAtTime(finalDayTime, PlanetInitializationMode::DeepTimeFormation, 4568U);
    if (!evaluateSurfaceLandingAvailability(finalDayTimeStatus).unlocked) {
        return fail("completed 4.568 Gyr planet in Day Time must remain unlocked");
    }

    // 7. SandboxShowcase planet (#597) unlocks 3D landing immediately regardless of step index.
    const auto sandboxAtZeroStatus = makeStatusAtTime(*stepZeroBoundary, PlanetInitializationMode::SandboxShowcase, 0U);
    const auto sandboxAvailability = evaluateSurfaceLandingAvailability(sandboxAtZeroStatus);
    if (!sandboxAvailability.unlocked || sandboxAvailability.lockReason != SurfaceLandingLockReason::None ||
        !formatSurfaceLandingLockedMessage(sandboxAvailability).empty()) {
        return fail("SandboxShowcase planet must always be unlocked for 3D landing");
    }

    return true;
}

} // namespace derivean::engine::test
