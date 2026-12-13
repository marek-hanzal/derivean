#include "SampleTimeChecks.hpp"
#include <initializer_list>
#include <type_traits>
#include <vector>

namespace derivean::simulation::test {
namespace {
using namespace sample;
using namespace time;
using enum SampleTimeError;

template <typename Duration>
concept DayTimeInput = requires(const SampleTime& time, Duration duration) { prepareDayTimeSample(time, duration); };
static_assert(DayTimeInput<ExactSeconds> && DayTimeInput<int> && !DayTimeInput<double>);
static_assert(!std::is_invocable_v<decltype(deepTimeBoundary), int, double>);
static_assert(!std::is_invocable_v<decltype(deepTimeTarget), const SampleTime&, double>);

std::vector<SampleTime> jump(int& failures, std::initializer_list<unsigned> advances) {
    auto time = deepTimeBoundary(0, 7).value();
    std::vector<SampleTime> boundaries;
    for (const auto advance : advances) {
        const auto target = deepTimeTarget(time, advance).value();
        const auto description = std::format("N=7 step {} + {} | expected step {}, actual {}", time.step, advance,
                                             time.step + advance, target);
        requireSimulationCondition(failures, target == time.step + advance, description.c_str());
        for (auto index = time.step; index < target; ++index) {
            const auto next = prepareDeepTimeSample(time).value();
            requireSimulationCondition(failures,
                                       next.after.step == index + 1 && next.after.stepCount == 7 &&
                                           next.after.mode == TimeMode::DeepTime &&
                                           next.physical.beginSeconds == time.elapsedSeconds,
                                       "N=7 one main step from the current boundary");
            requireSeconds(failures, "N=7 duration", next.physical.durationSeconds, horizon, 7);
            requireSeconds(failures, std::format("N=7 step {}", index + 1), next.after.elapsedSeconds,
                           (index + 1) * horizon, 7);
            time = next.after;
            boundaries.push_back(time);
        }
    }
    return boundaries;
}

void checkJumps(int& failures) {
    const auto direct = jump(failures, {5, 1});
    requireSimulationCondition(failures,
                               direct.size() == 6 && jump(failures, {2, 2, 1, 1}) == direct &&
                                   jump(failures, {1, 1, 1, 1, 1, 1}) == direct,
                               "N=7 +5, +2+2+1 and five singles agree on all five boundaries and the next step");
    const auto& second = direct.at(1);
    const auto pending = prepareDeepTimeSample(second).value();
    requireSimulationCondition(failures,
                               validatePreparedSample(second, pending).has_value() && pending.after == direct.at(2) &&
                                   second.step == 2 && prepareDeepTimeSample(second) == pending,
                               "discarding the third proposal leaves step two ready for the same retry");
    const auto& sixth = direct.at(5);
    requireSimulationCondition(failures, deepTimeTarget(sixth, 5) == 7 && deepTimeTarget(sixth, maximumIndex) == 7,
                               "6/7 plus five or the maximum advance stops at seven");
    const auto end = prepareDeepTimeSample(sixth).value().after;
    requireSeconds(failures, "7/7", end.elapsedSeconds, horizon);
    requireSimulationCondition(
        failures, deepTimeTarget(end, 5) == 7 && prepareDeepTimeSample(end) == std::unexpected(DeepTimeComplete),
        "no extra main step and no automatic entry into play");
}

void checkLastSteps(int& failures, std::uint64_t count, std::uint64_t stepTicks, std::uint64_t ticksPerSecond) {
    const Integer endTicks = Integer{horizon} * ticksPerSecond;
    auto time = deepTimeBoundary(count - 2, count).value();
    for (auto remaining : {2, 1}) {
        const auto next = prepareDeepTimeSample(time).value();
        const auto inputs = std::format("N={} remaining={}", count, remaining);
        requireSeconds(failures, inputs + " begin", next.physical.beginSeconds,
                       endTicks - remaining * Integer{stepTicks}, ticksPerSecond);
        requireSeconds(failures, inputs + " duration", next.physical.durationSeconds, stepTicks, ticksPerSecond);
        requireSimulationCondition(failures,
                                   next.after == deepTimeBoundary(count - remaining + 1, count).value() &&
                                       next.after.elapsedSeconds == time.elapsedSeconds + next.physical.durationSeconds,
                                   "adjacent boundaries match direct lookup and the sample ends exactly there");
        time = next.after;
    }
    requireSeconds(failures, "last boundary", time.elapsedSeconds, horizon);
}

void checkDayTime(int& failures) {
    constexpr std::uint64_t count = 1'441'551'168'000'000;
    const auto end = deepTimeBoundary(count, count).value();
    auto day = enterDayTime(end).value();
    requireSimulationCondition(failures,
                               end.mode == TimeMode::DeepTime && day.mode == TimeMode::DayTime && day.step == count &&
                                   day.stepCount == count && day.elapsedSeconds == end.elapsedSeconds,
                               "end of Deep Time and start of Day Time are distinct states at one instant");
    const Integer baseTicks = Integer{horizon} * 128;
    for (int tick = 1; tick <= 128; ++tick) {
        const auto next = prepareDayTimeSample(day, {1, 128}).value();
        requireSimulationCondition(failures,
                                   next.physical.beginSeconds == day.elapsedSeconds &&
                                       next.after.elapsedSeconds > day.elapsedSeconds &&
                                       next.after.mode == TimeMode::DayTime && next.after.step == count &&
                                       next.after.stepCount == count && validatePreparedSample(day, next),
                                   "each Day Time step advances from the last commit with fixed indices");
        requireSeconds(failures, std::format("Day Time tick {}/128", tick), next.after.elapsedSeconds, baseTicks + tick,
                       128);
        day = next.after;
    }
    requireSeconds(failures, "after 128 ticks", day.elapsedSeconds, horizon + 1);
    requireSimulationCondition(failures, day == prepareDayTimeSample(enterDayTime(end).value(), 1).value().after,
                               "one full second agrees with 128 individual samples");
}

void checkVariableDurations(int& failures) {
    const auto start = enterDayTime(deepTimeBoundary(7, 7).value()).value();
    const auto third = prepareDayTimeSample(start, {1, 3}).value();
    const auto fifth = prepareDayTimeSample(third.after, {1, 5}).value();
    const auto last = prepareDayTimeSample(fifth.after, {7, 15}).value();
    requireSeconds(failures, "Day Time 1/3 + 1/5", fifth.after.elapsedSeconds, Integer{horizon} * 15 + 8, 15);
    requireSeconds(failures, "Day Time 1/3 + 1/5 + 7/15", last.after.elapsedSeconds, horizon + 1);
    requireSimulationCondition(failures,
                               validatePreparedSample(third.after, fifth).has_value() &&
                                   validatePreparedSample(start, fifth) == std::unexpected(InconsistentSample),
                               "day sample validation requires its own confirmed start");
    auto changed = fifth;
    changed.physical.beginSeconds += ExactSeconds{1, 128};
    requireSimulationCondition(failures,
                               validatePreparedSample(third.after, changed) == std::unexpected(InconsistentSample),
                               "a valid end cannot hide a shifted day interval");
    changed = fifth;
    changed.after.stepCount += 1;
    requireSimulationCondition(failures,
                               validatePreparedSample(third.after, changed) == std::unexpected(InconsistentSample),
                               "a day interval cannot change the run's division");
}

void checkInvalidTimes(int& failures) {
    const auto start = deepTimeBoundary(0, 7).value();
    const auto day = enterDayTime(deepTimeBoundary(7, 7).value()).value();
    const Integer tooMany = Integer{maximumIndex} + 1;
    requireSimulationCondition(failures,
                               deepTimeBoundary(0, 0) == std::unexpected(InvalidStepCount) &&
                                   deepTimeBoundary(0, -1) == std::unexpected(InvalidStepCount) &&
                                   deepTimeBoundary(0, tooMany) == std::unexpected(InvalidStepCount),
                               "reject zero, negative and unrepresentable counts before division");
    requireSimulationCondition(failures,
                               deepTimeBoundary(-1, 7) == std::unexpected(InvalidStep) &&
                                   deepTimeBoundary(8, 7) == std::unexpected(InvalidStep) &&
                                   deepTimeTarget(start, -1) == std::unexpected(InvalidAdvance),
                               "reject negative steps and indices outside the run before unsigned narrowing");
    requireSimulationCondition(failures,
                               deepTimeTarget(start, 0) == 0 &&
                                   deepTimeTarget(deepTimeBoundary(maximumIndex - 1, maximumIndex).value(), tooMany) ==
                                       maximumIndex,
                               "an empty jump stays put and saturation precedes narrowing or addition");
    requireSimulationCondition(failures,
                               enterDayTime(start) == std::unexpected(DeepTimeIncomplete) &&
                                   prepareDayTimeSample(start, 1) == std::unexpected(InvalidMode) &&
                                   enterDayTime(day) == std::unexpected(InvalidMode) &&
                                   deepTimeTarget(day, 1) == std::unexpected(InvalidMode) &&
                                   prepareDeepTimeSample(day) == std::unexpected(InvalidMode),
                               "reject premature entry, double entry and wrong-mode requests");
    requireSimulationCondition(failures,
                               prepareDayTimeSample(day, 0) == std::unexpected(InvalidDuration) &&
                                   prepareDayTimeSample(day, {-1, 128}) == std::unexpected(InvalidDuration),
                               "zero and negative day durations cannot create samples");
    requireSimulationCondition(
        failures,
        validateSampleTime({}) == std::unexpected(InvalidStepCount) &&
            validateSampleTime({TimeMode::DeepTime, 2, 1, 0}) == std::unexpected(InvalidStep) &&
            validateSampleTime({TimeMode::DayTime, 6, 7, horizon}) == std::unexpected(InconsistentTime) &&
            validateSampleTime({TimeMode::DayTime, 7, 7, horizon - 1}) == std::unexpected(InconsistentTime),
        "restored indices and mode must be consistent with physical time");
    auto proposal = prepareDeepTimeSample(start).value();
    const auto next = proposal.after;
    requireSimulationCondition(failures, validatePreparedSample(next, proposal) == std::unexpected(InconsistentSample),
                               "a stale step cannot be accepted again");
    proposal.after.elapsedSeconds += ExactSeconds{1, 128};
    requireSimulationCondition(failures,
                               validatePreparedSample(start, proposal) == std::unexpected(InconsistentSample) &&
                                   prepareDeepTimeSample(proposal.after) == std::unexpected(InconsistentTime),
                               "reject a forged time even one tick off a valid boundary");
    proposal.after = next;
    proposal.physical.durationSeconds += 1;
    requireSimulationCondition(failures, validatePreparedSample(start, proposal) == std::unexpected(InconsistentSample),
                               "reject a forged duration even with a valid target time");
}
} // namespace

int runSampleTimeTests() {
    int failures = 0;
    checkJumps(failures);
    checkLastSteps(failures, 1'000'000'000, 720'775'584, 5);
    checkLastSteps(failures, 1'441'551'168'000'000, 100, 1);
    checkLastSteps(failures, maximumIndex, 9'610'341'120'000'000, 1'229'782'938'247'303'441);
    checkDayTime(failures);
    checkVariableDurations(failures);
    checkInvalidTimes(failures);
    sample::checkPhysicalIntervals(failures);
    return failures;
}
} // namespace derivean::simulation::test
