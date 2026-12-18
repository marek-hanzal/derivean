#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"

#include <format>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {
using namespace interval;

struct Exchange {
    IntervalPosition received;
    IntervalPosition returned;
};

void checkPosition(int& failures, const char* stage, const IntervalPosition& actual, const Interval& expectedInterval,
                   LocalCoordinate expected, std::source_location location = std::source_location::current()) {
    // All expected local fractions here are reduced and fit in one word. Check them without production arithmetic.
    const auto coordinate = actual.coordinate;
    auto description =
        std::format("{} | expected {}/{}, actual {}/{} (exact, dimensionless)", stage, expected.numerator.lower,
                    expected.denominator.lower, coordinate.numerator.lower, coordinate.denominator.lower);
    if (coordinate.numerator.upper || coordinate.denominator.upper) {
        description +=
            std::format(" with high words {} and {}", coordinate.numerator.upper, coordinate.denominator.upper);
    }
    if (actual.interval != expectedInterval) {
        description += " in the wrong interval";
    }
    requireSimulationCondition(failures,
                               actual.interval == expectedInterval && coordinate.numerator == expected.numerator &&
                                   coordinate.denominator == expected.denominator,
                               description.c_str(), location);
}

Exchange exchange(int& failures, const Interval& source, LocalCoordinate start, const Interval& target,
                  LocalCoordinate expected, std::source_location location = std::source_location::current()) try {
    const auto departure = bindPosition(source, start).value();
    const auto received = transferPosition(departure, target).value();
    checkPosition(failures, "position in target", received, target, expected, location);
    const auto returned = transferPosition(received, source).value();
    checkPosition(failures, "position back in source", returned, source, start, location);
    return {received, returned};
} catch (const std::bad_expected_access<IntervalError>& error) {
    throw std::runtime_error(std::format("Position at line {} from {}/{} to {}/{} failed with interval error {}",
                                         location.line(), start.numerator.lower, start.denominator.lower,
                                         expected.numerator.lower, expected.denominator.lower,
                                         static_cast<int>(error.error())));
}

void checkFifths(int& failures, const Interval& root) {
    const auto firstHalf = intervalPart(root, 0, 2).value();
    const auto secondHalf = intervalPart(root, 1, 2).value();
    const auto secondFifth = intervalPart(root, 1, 5).value();
    const auto thirdFifth = intervalPart(root, 2, 5).value();

    // (3/5 * 1/2 - 1/5) * 5 = 1/2. Both adjacent endpoints map to (1/2 - 2/5) * 5 = 1/2.
    const auto interior = exchange(failures, firstHalf, {3, 5}, secondFifth, {1, 2});
    checkPosition(failures, "first half in root", transferPosition(interior.received, root).value(), root, {3, 10});
    const auto left = exchange(failures, firstHalf, {1, 1}, thirdFifth, {1, 2});
    const auto right = exchange(failures, secondHalf, {0, 1}, thirdFifth, {1, 2});
    const auto boundary = positionIdentity(bindPosition(root, {1, 2}).value()).value();
    requireSimulationCondition(
        failures,
        positionIdentity(left.received).value() == boundary && positionIdentity(right.received).value() == boundary &&
            positionIdentity(left.returned).value() == boundary && positionIdentity(right.returned).value() == boundary,
        "both endpoints retain one boundary identity at 1/2 across both intervals");
}

bool separated(LocalCoordinate earlier, LocalCoordinate later, std::uint64_t denominator) {
    // Each operand has already been checked against its exact fraction, with both words at most 400.
    const auto difference =
        later.numerator.lower * earlier.denominator.lower - earlier.numerator.lower * later.denominator.lower;
    return earlier < later && difference * denominator == earlier.denominator.lower * later.denominator.lower;
}

void checkNested(int& failures, const Interval& root) {
    // Both branches select the last 1/10^18. Expressing a point in the first quarter multiplies its coordinate by 4.
    auto source = root;
    for (unsigned level = 0; level < 3; ++level) {
        source = intervalPart(source, 999'999, 1'000'000).value();
    }
    auto target = root;
    for (unsigned level = 0; level < 2; ++level) {
        target = intervalPart(target, 999'999'999, 1'000'000'000).value();
    }
    const auto quarter = intervalPart(target, 0, 4).value();
    const auto earlier = exchange(failures, source, {1, 400}, quarter, {1, 100});
    const auto later = exchange(failures, source, {1, 200}, quarter, {1, 50});
    requireSimulationCondition(failures,
                               separated(earlier.received.coordinate, later.received.coordinate, 100) &&
                                   separated(earlier.returned.coordinate, later.returned.coordinate, 400),
                               "ordered arrivals stay 1/100 apart in the quarter and 1/400 apart on return");
    const auto first = positionIdentity(earlier.received).value();
    const auto second = positionIdentity(later.received).value();
    const auto end = positionIdentity(bindPosition(root, {1, 1}).value()).value();
    requireSimulationCondition(failures,
                               first < second && second < end && positionIdentity(earlier.returned).value() == first &&
                                   positionIdentity(later.returned).value() == second,
                               "two distinct changes before the root endpoint keep their identities on return");
}
} // namespace

int runIntervalTests() {
    using namespace interval;
    int failures = 0;
    const auto root = rootInterval(17U);

    const auto parent = subinterval(root, {1U, 6U}, {2U, 3U}).value();
    const auto child = subinterval(parent, {1U, 7U}, {5U, 7U}).value();
    const auto selected = bindPosition(child, {1U, 4U}).value();
    const auto inParent = transferPosition(selected, parent).value();
    const auto identity = positionIdentity(selected).value();
    requireSimulationCondition(failures, inParent.coordinate == LocalCoordinate{2U, 7U},
                               "1/7 + 4/7 * 1/4 equals 2/7 in parent");
    requireSimulationCondition(failures, identity.coordinate == LocalCoordinate{13U, 42U},
                               "1/6 + 1/2 * 2/7 equals 13/42 in root");

    const auto rootPosition = bindPosition(root, {13U, 42U}).value();
    const auto roundTrip = transferPosition(rootPosition, child).value();
    requireSimulationCondition(failures, roundTrip.coordinate == LocalCoordinate{1U, 4U},
                               "inverse affine map recovers 1/4 in child");

    const auto partA = intervalPart(root, 0U, 4U).value();
    const auto partB = intervalPart(root, 1U, 4U).value();
    const auto boundaryLeft = positionIdentity(bindPosition(partA, {1U, 1U}).value()).value();
    const auto boundaryRight = positionIdentity(bindPosition(partB, {0U, 1U}).value()).value();
    requireSimulationCondition(failures, boundaryLeft == boundaryRight, "adjacent parts share exact boundary");

    requireSimulationCondition(failures, !subinterval(root, {1U, 2U}, {1U, 2U}).has_value(),
                               "empty subinterval rejected");
    requireSimulationCondition(failures, !intervalPart(root, 4U, 4U).has_value(), "out-of-range part rejected");
    requireSimulationCondition(failures, !intervalPart(root, 0U, 0U).has_value(), "zero part count rejected");
    checkFifths(failures, root);
    checkNested(failures, root);
    return failures;
}

} // namespace derivean::simulation::test
