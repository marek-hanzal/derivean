#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace interval;
using enum IntervalError;

constexpr auto largestWord = std::numeric_limits<std::uint64_t>::max();
constexpr IntervalInteger largestInteger{largestWord, largestWord};

void checkInvalidInputs(int& failures, const Interval& root) {
    requireSimulationCondition(failures, intervalBounds({}) == std::unexpected(MissingInterval),
                               "no bounds for a missing interval");
    requireSimulationCondition(failures, intervalPart({}, 0, 1) == std::unexpected(MissingInterval),
                               "no division without a parent");
    requireSimulationCondition(failures, intervalPart(root, 0, 0) == std::unexpected(ZeroPartCount),
                               "division into zero parts fails");
    requireSimulationCondition(failures,
                               intervalPart(root, largestWord, largestWord) == std::unexpected(InvalidPartIndex),
                               "index == count fails before increment at the maximum count");
    requireSimulationCondition(failures, subinterval(root, {0, 0}, {1, 1}) == std::unexpected(ZeroDenominator),
                               "undefined lower endpoint fails");
    requireSimulationCondition(failures,
                               subinterval(root, {0, 1}, {2, 1}) == std::unexpected(CoordinateOutsideInterval),
                               "upper endpoint above one fails");
    requireSimulationCondition(failures, subinterval(root, {2, 4}, {1, 2}) == std::unexpected(EmptyOrReversedInterval),
                               "2/4 and 1/2 form an empty interval");
    requireSimulationCondition(failures, subinterval(root, {2, 3}, {1, 3}) == std::unexpected(EmptyOrReversedInterval),
                               "reversed endpoints fail");
    requireSimulationCondition(failures, bindPosition({}, {0, 1}) == std::unexpected(MissingInterval),
                               "binding requires an interval");
    requireSimulationCondition(failures, bindPosition(root, {1, 0}) == std::unexpected(ZeroDenominator),
                               "undefined local coordinate fails");
    requireSimulationCondition(failures, bindPosition(root, {4, 3}) == std::unexpected(CoordinateOutsideInterval),
                               "local coordinate above one fails");
    requireSimulationCondition(failures, transferPosition({root, {1, 0}}, root) == std::unexpected(ZeroDenominator),
                               "transfer rechecks externally supplied positions");
    requireSimulationCondition(failures, transferPosition({root, {1, 1}}, {}) == std::unexpected(MissingInterval),
                               "no transfer to a missing target");
    requireSimulationCondition(failures, positionIdentity({{}, {1, 1}}) == std::unexpected(MissingInterval),
                               "no identity without an interval");
}

void checkRootIdentity(int& failures, const Interval& root) {
    const auto identity = intervalBounds(root).value().rootIdentity;
    const auto sameRoot = rootInterval(identity);
    const auto differentRoot = rootInterval(identity + 1);
    const auto first = bindPosition(root, {1, 2}).value();
    const auto second = bindPosition(differentRoot, {1, 2}).value();
    const auto firstIdentity = positionIdentity(first).value();
    const auto secondIdentity = positionIdentity(second).value();
    requireSimulationCondition(failures,
                               firstIdentity != secondIdentity &&
                                   (firstIdentity <=> secondIdentity) == std::partial_ordering::unordered,
                               "1/2 in different roots is distinct and unordered");
    requireSimulationCondition(failures, transferPosition(first, differentRoot) == std::unexpected(UnrelatedRoots),
                               "positions from different roots have no common ancestor");
    const auto restored = transferPosition(first, sameRoot).value();
    requireSimulationCondition(failures,
                               restored.interval == sameRoot && positionIdentity(restored).value() == firstIdentity,
                               "reconstruction with the same root identity preserves position");

    const auto middle = subinterval(root, {1, 3}, {2, 3}).value();
    for (const auto coordinate : {LocalCoordinate{1, 4}, LocalCoordinate{3, 4}}) {
        const auto outside = bindPosition(root, coordinate).value();
        requireSimulationCondition(failures, transferPosition(outside, middle) == std::unexpected(OutsideTarget),
                                   "1/4 and 3/4 lie outside [1/3,2/3] and cannot snap to either end");
    }
}

void checkRangeExhaustion(int& failures, const Interval& root) {
    const auto last = intervalPart(root, largestWord - 1, largestWord).value();
    const auto bounds = intervalBounds(last).value();
    requireSimulationCondition(failures,
                               bounds.end.numerator == IntervalInteger{largestWord} &&
                                   bounds.end.denominator == IntervalInteger{largestWord},
                               "the last part preserves the maximum count even at its upper endpoint");
    const auto tail = intervalPart(last, largestWord - 1, largestWord).value();
    // With M = 2^64 - 1 the start 1 - 1/M^2 fits. Its midpoint 1 - 1/(2 M^2) does not.
    requireSimulationCondition(failures, intervalPart(tail, 1, 2) == std::unexpected(RangeExhausted),
                               "next bisection requires a 129-bit boundary");
    requireSimulationCondition(failures, bindPosition(tail, {1, 2}) == std::unexpected(RangeExhausted),
                               "unrepresentable interior position fails during binding");
    requireSimulationCondition(failures, positionIdentity({tail, {1, 2}}) == std::unexpected(RangeExhausted),
                               "unrepresentable interior position has no rounded identity");
    const auto retained = transferPosition(bindPosition(tail, {1, 1}).value(), root).value();
    requireSimulationCondition(failures, retained.coordinate == LocalCoordinate{1, 1},
                               "the valid final endpoint survives a failed bisection");

    const LocalCoordinate smallest{IntervalInteger{1}, largestInteger};
    const auto nearZero = bindPosition(root, smallest).value();
    const auto target = subinterval(root, {0, 1}, {2, 7}).value();
    // 7 does not divide 2^128 - 1. The result 7 / (2 * (2^128 - 1)) cannot be reduced.
    requireSimulationCondition(failures, transferPosition(nearZero, target) == std::unexpected(RangeExhausted),
                               "a representable root location can exceed local storage without rounding to zero");
    requireSimulationCondition(failures, transferPosition(nearZero, root).value().coordinate == smallest,
                               "a failed transfer keeps the smallest representable positive location");
}

void checkWideIntermediates(int& failures, const Interval& root) {
    // With M = 2^128 - 1, consecutive fractions differ by 1 / (M * (M - 1)).
    constexpr IntervalInteger previous{largestWord - 1, largestWord};
    const LocalCoordinate lower{{largestWord - 2, largestWord}, previous};
    const LocalCoordinate upper{previous, largestInteger};
    const auto narrow = subinterval(root, lower, upper).value();
    requireSimulationCondition(failures, lower < upper && lower != upper,
                               "the full 256-bit products differ by exactly one");
    const auto begin = bindPosition(root, lower).value();
    const auto end = bindPosition(root, upper).value();
    const auto finalSegment = subinterval(root, upper, {1, 1}).value();
    requireSimulationCondition(failures, transferPosition(begin, finalSegment) == std::unexpected(OutsideTarget),
                               "a point 1 / (M * (M - 1)) below the target stays outside");
    requireSimulationCondition(failures,
                               transferPosition(end, finalSegment).value().coordinate == LocalCoordinate{0, 1},
                               "the adjacent root fraction is exactly the target boundary");
    requireSimulationCondition(failures,
                               transferPosition(begin, narrow).value().coordinate == LocalCoordinate{0, 1} &&
                                   transferPosition(end, narrow).value().coordinate == LocalCoordinate{1, 1},
                               "large intermediate width denominators cancel before range checking");
    requireSimulationCondition(failures,
                               transferPosition(bindPosition(narrow, {1, 1}).value(), root).value().coordinate == upper,
                               "a reduced endpoint on the storage limit is exact");
}
} // namespace

void checkIntervalLimits(int& failures, const interval::Interval& root) {
    checkInvalidInputs(failures, root);
    checkRootIdentity(failures, root);
    checkRangeExhaustion(failures, root);
    checkWideIntermediates(failures, root);
}
} // namespace derivean::simulation::test
