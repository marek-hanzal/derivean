#include "SimulationTestSupport.hpp"
#include "graph-rejection/PassBoundary.hpp"
#include <format>
#include <stdexcept>

namespace derivean::simulation::test::boundary {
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
    const Initial initial{7};
    const Arrival departure{bindPosition(source, start).value()};
    const auto [offered, forward, local] = Control::evaluate<"offer">(Previous{initial.value}, departure);
    checkPosition(failures, "offer to second area", forward.value.position, source, start, location);
    const auto received = transferPosition(forward.value.position, target).value();
    checkPosition(failures, "arrival in second area", received, target, expected, location);
    const auto [next, backward] = Control::evaluate<"reply">(offered, Available{3}, Arrival{received});
    checkPosition(failures, "reply to first area", backward.value.position, target, expected, location);
    const auto returned = transferPosition(backward.value.position, source).value();
    checkPosition(failures, "arrival back in first area", returned, source, start, location);
    const auto repeated = Control::evaluate<"offer">(Previous{next.value}, Arrival{returned});
    requireSimulationCondition(failures,
                               local.value == start && forward.value.area == secondArea &&
                                   backward.value.area == firstArea &&
                                   std::get<Forward>(repeated).value.area == secondArea,
                               "both changes and the repeated offer address their respective areas", location);
    requireSimulationCondition(failures,
                               offered.value == 7 && next.value == 3 && std::get<Offered>(repeated).value == 3,
                               "the initial 7 J bound stays intact while the next offer reads the 3 J reply", location);
    return {received, returned};
} catch (const std::bad_expected_access<IntervalError>& error) {
    throw std::runtime_error(std::format("Wake at line {} from {}/{} to {}/{} failed with interval error {}",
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
        "both endpoints retain one boundary identity at 1/2 through both wakes");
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

void checkWakePositions(int& failures) {
    const auto root = interval::rootInterval(31);
    checkFifths(failures, root);
    checkNested(failures, root);
}
} // namespace derivean::simulation::test::boundary
