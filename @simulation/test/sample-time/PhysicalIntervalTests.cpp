#include "SampleTimeChecks.hpp"
#include "interval/fn/Intervals.hpp"

namespace derivean::simulation::test::sample {
namespace {
using namespace time;
using namespace interval;

void checkModeBoundary(int& failures, const Interval& root) {
    const auto full = prepareDeepTimeSample(deepTimeBoundary(0, 1).value()).value();
    const auto finalFour = subinterval(root, {horizon - 4, horizon}, {1, 1}).value();
    const auto segment = physicalInterval(full.physical, finalFour).value();
    requireSeconds(failures, "final four seconds of N=1", segment.beginSeconds, horizon - 4);
    requireSeconds(failures, "final four seconds", segment.durationSeconds, 4);
    constexpr std::uint64_t count = horizon / 4;
    const auto lastStep = prepareDeepTimeSample(deepTimeBoundary(count - 1, count).value()).value();
    requireSimulationCondition(failures, lastStep.physical == segment,
                               "the final four seconds have the same physical extent for both divisions");

    const auto day = prepareDayTimeSample(enterDayTime(full.after).value(), 6).value();
    const auto combined = PhysicalInterval{horizon - 4, 10};
    requireSimulationCondition(failures,
                               physicalInterval(combined, subinterval(root, {0, 1}, {2, 5}).value()) == segment &&
                                   physicalInterval(combined, subinterval(root, {2, 5}, {1, 1}).value()) ==
                                       day.physical,
                               "the two samples meet exactly at 4/10 of the uninterrupted event");
    requireSeconds(failures, "after the first six day seconds", day.after.elapsedSeconds, horizon + 6);

    const auto finalSecond = intervalPart(finalFour, 3, 4).value();
    const auto arrivals = subinterval(finalSecond, {1, 400}, {1, 200}).value();
    const auto spacing = physicalInterval(full.physical, arrivals).value();
    requireSeconds(failures, "2.5 ms after T-1 s", spacing.beginSeconds, Integer{horizon - 1} * 400 + 1, 400);
    requireSeconds(failures, "5 ms after T-1 s", spacing.beginSeconds + spacing.durationSeconds,
                   Integer{horizon - 1} * 200 + 1, 200);
    requireSeconds(failures, "arrival spacing", spacing.durationSeconds, 1, 400);
}

void checkNesting(int& failures, const Interval& root) {
    auto source = root;
    for (int level = 0; level < 3; ++level) {
        source = intervalPart(source, 999'999, 1'000'000).value();
    }
    const auto tail = intervalPart(root, 999'999'999, 1'000'000'000).value();
    const auto target = intervalPart(tail, 999'999'999, 1'000'000'000).value();
    const auto quarter = intervalPart(target, 0, 4).value();
    const auto first = transferPosition(bindPosition(source, {1, 400}).value(), quarter).value();
    const auto second = transferPosition(bindPosition(source, {1, 200}).value(), quarter).value();
    const auto received = subinterval(quarter, first.coordinate, second.coordinate).value();
    const auto original = subinterval(source, {1, 400}, {1, 200}).value();
    const Integer scale = Integer{1'000'000'000'000'000'000} * 400;
    const auto full = prepareDeepTimeSample(deepTimeBoundary(0, 1).value()).value();
    const auto deep = physicalInterval(full.physical, received).value();
    requireSimulationCondition(failures, physicalInterval(full.physical, original) == deep,
                               "the exact epoch and spacing survive the S02 wake transfer");
    requireSeconds(failures, "deep nested begin", deep.beginSeconds, (scale - 399) * horizon, scale);
    requireSeconds(failures, "deep nested spacing", deep.durationSeconds, horizon, scale);

    const auto tick = prepareDayTimeSample(enterDayTime(full.after).value(), {1, 128}).value();
    const auto day = physicalInterval(tick.physical, received).value();
    requireSeconds(failures, "nested Day Time begin", day.beginSeconds, Integer{horizon} * 128 * scale + scale - 399,
                   scale * 128);
    requireSeconds(failures, "nested Day Time spacing", day.durationSeconds, 1, scale * 128);
}

void checkLimits(int& failures, const Interval& root) {
    // At M=2^128-1 the two legal S02 endpoints are separated by 1/(M*(M-1)).
    constexpr IntervalInteger largest{maximumIndex, maximumIndex};
    constexpr IntervalInteger previous{maximumIndex - 1, maximumIndex};
    const auto narrow = subinterval(root, {{maximumIndex - 2, maximumIndex}, previous}, {previous, largest}).value();
    const PhysicalInterval sample{horizon, {1, 128}};
    const auto mapped = physicalInterval(sample, narrow).value();
    const Integer maximum = (Integer{1} << 128) - 1;
    requireSeconds(failures, "256-bit denominator within a day tick", mapped.durationSeconds, 1,
                   128 * maximum * (maximum - 1));
    requireSeconds(failures, "upper endpoint", mapped.beginSeconds + mapped.durationSeconds,
                   Integer{horizon} * 128 * maximum + maximum - 1, 128 * maximum);
    requireSimulationCondition(failures,
                               intervalPart(narrow, 0, 2) == std::unexpected(IntervalError::RangeExhausted) &&
                                   physicalInterval(sample, narrow) == mapped &&
                                   physicalInterval(sample, root) == sample,
                               "failed refinement preserves both the interval and sample root");
    using enum SampleTimeError;
    requireSimulationCondition(failures,
                               physicalInterval(sample, {}) == std::unexpected(MissingInterval) &&
                                   physicalInterval({-1, 1}, root) == std::unexpected(InconsistentTime) &&
                                   physicalInterval({0, 0}, root) == std::unexpected(InvalidDuration) &&
                                   physicalInterval({1, -1}, root) == std::unexpected(InvalidDuration),
                               "reject missing intervals, negative epochs and nonpositive durations");
}
} // namespace

void checkPhysicalIntervals(int& failures) {
    const auto root = interval::rootInterval(71);
    checkModeBoundary(failures, root);
    checkNesting(failures, root);
    checkLimits(failures, root);
}
} // namespace derivean::simulation::test::sample
