#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::test {

int runSampleTimeTests() {
    using namespace time;
    using namespace interval;
    int failures = 0;

    constexpr std::uint64_t deepTimeSeconds = chronology::planetGenerationYears * chronology::secondsPerJulianYear;
    const auto start = deepTimeBoundary(0U, 4568U).value();
    requireSimulationCondition(failures, start.elapsedSeconds == ExactSeconds{0}, "step 0 starts at 0 s");
    const auto end = deepTimeBoundary(4568U, 4568U).value();
    requireSimulationCondition(failures, end.elapsedSeconds == ExactSeconds{deepTimeSeconds},
                               "final step reaches exact 4.568 Gyr horizon");

    const auto firstSample = prepareDeepTimeSample(start).value();
    requireSimulationCondition(failures, firstSample.physical.durationSeconds == ExactSeconds{deepTimeSeconds, 4568U},
                               "default Deep Time step is exactly 1 Myr");
    requireSimulationCondition(failures, validatePreparedSample(start, firstSample).has_value(),
                               "prepared Deep Time sample validates");

    // 1. Bidirectional Deep Time <-> Day Time at Step 0 with fractional rational duration.
    const auto dayAtStart = enterDayTime(start).value();
    requireSimulationCondition(
        failures, dayAtStart.mode == TimeMode::DayTime && dayAtStart.step == 0U && dayAtStart.elapsedSeconds == 0,
        "enterDayTime succeeds at step 0 preserving step and elapsedSeconds");
    const auto startPlusHour = prepareDayTimeSample(dayAtStart, ExactSeconds{3600}).value();
    const auto startPlusFraction = prepareDayTimeSample(startPlusHour.after, ExactSeconds{1U, 3U}).value();
    const auto backAtStart = returnToDeepTime(startPlusFraction.after).value();
    const ExactSeconds expectedNudged = ExactSeconds{3600} + ExactSeconds{1U, 3U};
    requireSimulationCondition(failures,
                               backAtStart.mode == TimeMode::DeepTime && backAtStart.step == 0U &&
                                   backAtStart.stepCount == 4568U && backAtStart.elapsedSeconds == expectedNudged,
                               "returnToDeepTime at step 0 preserves exact fractional elapsedSeconds");
    const auto resumedStepOne = prepareDeepTimeSample(backAtStart).value();
    const auto stepOneBoundary = deepTimeBoundary(1U, 4568U).value();
    requireSimulationCondition(failures,
                               resumedStepOne.physical.beginSeconds == expectedNudged &&
                                   resumedStepOne.physical.durationSeconds ==
                                       stepOneBoundary.elapsedSeconds - expectedNudged &&
                                   resumedStepOne.physical.beginSeconds + resumedStepOne.physical.durationSeconds ==
                                       stepOneBoundary.elapsedSeconds &&
                                   resumedStepOne.after == stepOneBoundary,
                               "prepareDeepTimeSample from nudged step 0 lands cleanly on step 1 boundary");
    requireSimulationCondition(failures, validatePreparedSample(backAtStart, resumedStepOne).has_value(),
                               "prepared nudged Deep Time sample validates");

    // 2. Bidirectional switching at mid-run epoch (step 10 / 4568).
    const auto midRun = deepTimeBoundary(10U, 4568U).value();
    const auto midDay = enterDayTime(midRun).value();
    const auto midDayStep = prepareDayTimeSample(midDay, ExactSeconds{86400}).value();
    const auto midBack = returnToDeepTime(midDayStep.after).value();
    const auto midNext = prepareDeepTimeSample(midBack).value();
    const auto stepElevenBoundary = deepTimeBoundary(11U, 4568U).value();
    requireSimulationCondition(
        failures,
        midBack.mode == TimeMode::DeepTime && midBack.step == 10U && midNext.after == stepElevenBoundary &&
            midNext.physical.beginSeconds + midNext.physical.durationSeconds == stepElevenBoundary.elapsedSeconds,
        "mid-run Day Time visit returns to Deep Time and completes cleanly to step 11");

    // 3. Crossing multiple Deep Time boundaries during Day Time advances step cleanly on returnToDeepTime.
    constexpr std::uint64_t tenSecondStepCount = deepTimeSeconds / 10U;
    const auto tenSecondStepTwo = deepTimeBoundary(2U, tenSecondStepCount).value();
    const auto tenSecondDay = enterDayTime(tenSecondStepTwo).value();
    const auto crossedBoundaries = prepareDayTimeSample(tenSecondDay, ExactSeconds{35}).value();
    const auto crossedBack = returnToDeepTime(crossedBoundaries.after).value();
    requireSimulationCondition(failures,
                               crossedBack.mode == TimeMode::DeepTime && crossedBack.step == 5U &&
                                   crossedBack.elapsedSeconds == ExactSeconds{55},
                               "returnToDeepTime advances step from 2 to 5 after +35 s on 10 s Deep Time grid");
    const auto finishStepSix = prepareDeepTimeSample(crossedBack).value();
    requireSimulationCondition(failures,
                               finishStepSix.physical.durationSeconds == ExactSeconds{5} &&
                                   finishStepSix.after.step == 6U &&
                                   finishStepSix.after.elapsedSeconds == ExactSeconds{60},
                               "prepareDeepTimeSample finishes remaining 5 s to reach step 6 boundary");

    // 4. Crossing exact Deep Time horizon (4.568 Gyr) during Day Time and returning cleanly.
    const auto nearEnd = deepTimeBoundary(3U, 4U).value();
    const auto nearEndDay = enterDayTime(nearEnd).value();
    const auto pastHorizon = prepareDayTimeSample(nearEndDay, ExactSeconds{deepTimeSeconds / 4U + 120U}).value();
    const auto backPastHorizon = returnToDeepTime(pastHorizon.after).value();
    requireSimulationCondition(failures,
                               backPastHorizon.mode == TimeMode::DeepTime && backPastHorizon.step == 4U &&
                                   backPastHorizon.elapsedSeconds == ExactSeconds{deepTimeSeconds + 120U} &&
                                   validateSampleTime(backPastHorizon).has_value(),
                               "returnToDeepTime past horizon clamps step to stepCount while keeping elapsedSeconds");
    requireSimulationCondition(failures, !prepareDeepTimeSample(backPastHorizon).has_value(),
                               "prepareDeepTimeSample at stepCount past horizon reports DeepTimeComplete");
    const auto reenteredDay = enterDayTime(backPastHorizon).value();
    requireSimulationCondition(failures,
                               reenteredDay.mode == TimeMode::DayTime && reenteredDay.step == 4U &&
                                   reenteredDay.elapsedSeconds == ExactSeconds{deepTimeSeconds + 120U},
                               "re-entering Day Time past horizon preserves exact elapsedSeconds");

    // 5. Maximum uint64 stepCount boundary crossing in Day Time (exact binary search, zero overflow).
    constexpr std::uint64_t maximumStepCount = std::numeric_limits<std::uint64_t>::max();
    const auto maximumStart = deepTimeBoundary(0U, maximumStepCount).value();
    const auto maximumDay = enterDayTime(maximumStart).value();
    const auto maximumDayOneSecond = prepareDayTimeSample(maximumDay, ExactSeconds{1}).value();
    const auto maximumBack = returnToDeepTime(maximumDayOneSecond.after).value();
    const auto lowerBound = deepTimeBoundary(maximumBack.step, maximumStepCount).value();
    const auto upperBound = deepTimeBoundary(maximumBack.step + 1U, maximumStepCount).value();
    requireSimulationCondition(failures,
                               maximumBack.mode == TimeMode::DeepTime && maximumBack.step > 0U &&
                                   lowerBound.elapsedSeconds <= maximumBack.elapsedSeconds &&
                                   maximumBack.elapsedSeconds < upperBound.elapsedSeconds &&
                                   validateSampleTime(maximumBack).has_value(),
                               "returnToDeepTime resolves exact step bracket at maximum uint64 stepCount");

    // 6. End-run Day Time exact rational arithmetic & SimulationClock preservation.
    const auto dayStart = enterDayTime(end).value();
    const auto thirdSecond = prepareDayTimeSample(dayStart, ExactSeconds{1U, 3U}).value();
    const auto twoThirds = prepareDayTimeSample(thirdSecond.after, ExactSeconds{1U, 3U}).value();
    const auto oneSecond = prepareDayTimeSample(twoThirds.after, ExactSeconds{1U, 3U}).value();
    requireSimulationCondition(failures, oneSecond.after.elapsedSeconds == ExactSeconds{deepTimeSeconds + 1U},
                               "three 1/3 s Day Time steps sum to exactly 1 s beyond 4.568 Gyr");

    const auto clock = oneSecond.after.elapsedSeconds.toSimulationClock();
    const auto unsignedDeepTime = static_cast<std::uint64_t>(deepTimeSeconds);
    const double reconstructedDelta =
        (clock.epochSeconds - static_cast<double>(unsignedDeepTime & ~std::uint64_t{0xFFFFFFFFULL})) +
        (clock.localSeconds - static_cast<double>(unsignedDeepTime & std::uint64_t{0xFFFFFFFFULL}));
    requireSimulationNear(failures, "SimulationClock preserves 1 s offset at 4.568 Gyr", reconstructedDelta, 1.0,
                          1.0e-12, "s");

    const auto root = rootInterval(1U);
    const auto half = intervalPart(root, 1U, 2U).value();
    const auto mapped = physicalInterval(firstSample.physical, half).value();
    requireSimulationCondition(failures,
                               mapped.beginSeconds + mapped.durationSeconds == firstSample.after.elapsedSeconds,
                               "second half subinterval meets sample end exactly");

    // 7. Rejections and bounds validation.
    requireSimulationCondition(failures, !deepTimeBoundary(0U, 0U).has_value(), "zero stepCount rejected");
    requireSimulationCondition(failures, !deepTimeBoundary(5U, 4U).has_value(), "step beyond stepCount rejected");
    requireSimulationCondition(failures, !enterDayTime(dayStart).has_value(), "enterDayTime rejected in Day Time");
    requireSimulationCondition(failures, !returnToDeepTime(start).has_value(),
                               "returnToDeepTime rejected in Deep Time");
    requireSimulationCondition(failures, !prepareDayTimeSample(dayStart, ExactSeconds{0}).has_value(),
                               "zero Day Time duration rejected");
    requireSimulationCondition(
        failures, !prepareDayTimeSample(dayStart, ExactSeconds{std::numeric_limits<std::int64_t>::max()}).has_value(),
        "overflowing Day Time duration rejected");
    const SampleTime inconsistentDeepTime{TimeMode::DeepTime, 0U, 4568U, stepOneBoundary.elapsedSeconds};
    requireSimulationCondition(failures, !validateSampleTime(inconsistentDeepTime).has_value(),
                               "Deep Time elapsedSeconds reaching next step boundary is rejected");
    const SampleTime backwardDayTime{TimeMode::DayTime, 1U, 4568U, ExactSeconds{0}};
    requireSimulationCondition(failures, !validateSampleTime(backwardDayTime).has_value(),
                               "Day Time elapsedSeconds before step boundary is rejected");
    return failures;
}

} // namespace derivean::simulation::test
