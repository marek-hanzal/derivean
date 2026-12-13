#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include <format>
#include <numeric>
#include <string>
#include <type_traits>

namespace derivean::simulation::test {
void checkIntervalLimits(int& failures, const interval::Interval& root);

namespace {
using namespace interval;
static_assert(!std::is_convertible_v<LocalCoordinate, IntervalPosition>);
static_assert(!std::is_invocable_v<decltype(transferPosition), LocalCoordinate, Interval>);

std::string digits(IntervalInteger value) {
    return value.upper ? std::format("0x{:x}{:016x}", value.upper, value.lower) : std::to_string(value.lower);
}

// Compare stored words directly, independently of the production rational operators.
void requireFraction(int& failures, const char* inputs, LocalCoordinate actual, LocalCoordinate expected,
                     std::source_location location = std::source_location::current()) {
    const auto description =
        std::format("{} | expected {}/{}, actual {}/{} (dimensionless, exact)", inputs, digits(expected.numerator),
                    digits(expected.denominator), digits(actual.numerator), digits(actual.denominator));
    requireSimulationCondition(failures,
                               actual.numerator == expected.numerator && actual.denominator == expected.denominator,
                               description.c_str(), location);
}

void checkDifferentDivisions(int& failures, const Interval& root) {
    const auto firstHalf = intervalPart(root, 0, 2).value();
    const auto secondFifth = intervalPart(root, 1, 5).value();
    const auto change = bindPosition(firstHalf, {3, 5}).value();
    const auto received = transferPosition(change, secondFifth).value();
    requireFraction(failures, "3/5 of first half in root", transferPosition(change, root).value().coordinate, {3, 10});
    requireFraction(failures, "(3/10 - 1/5) * 5 in second fifth", received.coordinate, {1, 2});
    requireSimulationCondition(failures, received.interval == secondFifth, "receiver retains the requested interval");
    requireFraction(failures, "return to first half", transferPosition(received, firstHalf).value().coordinate, {3, 5});
    requireSimulationCondition(failures, positionIdentity(change).value() == positionIdentity(received).value(),
                               "re-expression retains position identity");

    const auto repeated = intervalBounds(intervalPart(root, 1, 5).value()).value();
    requireSimulationCondition(failures, repeated.parent == root, "another division leaves the root unchanged");
    requireFraction(failures, "second fifth begins", repeated.begin, {1, 5});
    requireFraction(failures, "second fifth ends", repeated.end, {2, 5});
}

void checkSharedBoundary(int& failures, const Interval& root) {
    const auto firstHalf = intervalPart(root, 0, 2).value();
    const auto secondHalf = intervalPart(root, 1, 2).value();
    const auto thirdFifth = intervalPart(root, 2, 5).value();
    const auto left = bindPosition(firstHalf, {1, 1}).value();
    const auto right = bindPosition(secondHalf, {0, 1}).value();
    const auto boundary = positionIdentity(left).value();
    const auto equivalent = bindPosition(root, {4, 8}).value();
    requireSimulationCondition(
        failures, boundary == positionIdentity(right).value() && boundary == positionIdentity(equivalent).value(),
        "adjacent endpoints and 4/8 have one identity");
    requireFraction(failures, "reduced identity of 4/8", positionIdentity(equivalent).value().coordinate, {1, 2});
    requireFraction(failures, "left endpoint viewed from second half",
                    transferPosition(left, secondHalf).value().coordinate, {0, 1});
    requireFraction(failures, "right endpoint viewed from first half",
                    transferPosition(right, firstHalf).value().coordinate, {1, 1});
    for (const auto& position : {left, right}) {
        const auto inside = transferPosition(position, thirdFifth).value();
        requireFraction(failures, "(1/2 - 2/5) * 5 in third fifth", inside.coordinate, {1, 2});
        requireSimulationCondition(failures, positionIdentity(inside).value() == boundary,
                                   "both expressions identify the same interior point in the third fifth");
    }
}

Interval selectTail(Interval parent, std::uint64_t count, unsigned depth) {
    for (unsigned level = 0; level < depth; ++level) {
        parent = intervalPart(parent, count - 1, count).value();
    }
    return parent;
}

void checkDeepNesting(int& failures, const Interval& root) {
    const auto source = selectTail(root, 1'000'000, 3);
    const auto destination = selectTail(root, 1'000'000'000, 2);
    const auto quarter = intervalPart(destination, 0, 4).value();
    const auto beginning = positionIdentity(bindPosition(source, {0, 1}).value()).value();
    const auto end = positionIdentity(bindPosition(source, {1, 1}).value()).value();
    requireFraction(failures, "start of last 1/10^18", beginning.coordinate,
                    {999'999'999'999'999'999, 1'000'000'000'000'000'000});
    requireFraction(failures, "end of last 1/10^18", end.coordinate, {1, 1});
    requireSimulationCondition(failures,
                               beginning == positionIdentity(bindPosition(destination, {0, 1}).value()).value() &&
                                   end == positionIdentity(bindPosition(destination, {1, 1}).value()).value(),
                               "three millionths and two billionths select identical bounds");

    const auto first = bindPosition(source, {1, 400}).value();
    const auto second = bindPosition(source, {1, 200}).value();
    const auto firstReceived = transferPosition(first, quarter).value();
    const auto secondReceived = transferPosition(second, quarter).value();
    requireFraction(failures, "1/400 in first quarter", firstReceived.coordinate, {1, 100});
    requireFraction(failures, "1/200 in first quarter", secondReceived.coordinate, {1, 50});

    // (D * 10^18 - D + 1) / (D * 10^18), split into low and high words by division by 2^64.
    requireFraction(failures, "1/400 in root", transferPosition(firstReceived, root).value().coordinate,
                    {{12'618'374'452'099'415'665ULL, 21}, {12'618'374'452'099'416'064ULL, 21}});
    requireFraction(failures, "1/200 in root", transferPosition(secondReceived, root).value().coordinate,
                    {{15'532'559'262'904'483'641ULL, 10}, {15'532'559'262'904'483'840ULL, 10}});

    const auto earlier = positionIdentity(firstReceived).value();
    const auto later = positionIdentity(secondReceived).value();
    requireSimulationCondition(failures, beginning < earlier && earlier < later && later < end,
                               "both interior identities are ordered and distinct from the final boundary");
    const auto firstReturned = transferPosition(firstReceived, source).value().coordinate;
    const auto secondReturned = transferPosition(secondReceived, source).value().coordinate;
    requireFraction(failures, "return of first point", firstReturned, {1, 400});
    requireFraction(failures, "return of second point", secondReturned, {1, 200});
    const auto numerator = secondReturned.numerator.lower * firstReturned.denominator.lower -
                           firstReturned.numerator.lower * secondReturned.denominator.lower;
    const auto denominator = firstReturned.denominator.lower * secondReturned.denominator.lower;
    const auto divisor = std::gcd(numerator, denominator);
    if (divisor == 0) {
        requireSimulationCondition(failures, false, "returned spacing is undefined");
        return;
    }
    requireFraction(failures, "returned spacing", {numerator / divisor, denominator / divisor}, {1, 400});
}

void checkNonuniform(int& failures, const Interval& root) {
    const auto parent = subinterval(root, {1, 6}, {2, 3}).value();
    const auto child = subinterval(parent, {1, 7}, {5, 7}).value();
    const auto selected = bindPosition(child, {1, 4}).value();
    requireFraction(failures, "1/7 + 4/7 * 1/4", transferPosition(selected, parent).value().coordinate, {2, 7});
    requireFraction(failures, "1/6 + 1/2 * 2/7", positionIdentity(selected).value().coordinate, {13, 42});
    const auto rootPosition = bindPosition(root, {13, 42}).value();
    requireFraction(failures, "inverse affine maps", transferPosition(rootPosition, child).value().coordinate, {1, 4});
    const auto bounds = intervalBounds(child).value();
    requireSimulationCondition(failures,
                               bounds.parent == parent && intervalBounds(bounds.parent).value().parent == root,
                               "the original chain of parents survives");
}
} // namespace

int runIntervalTests() {
    int failures = 0;
    const auto root = interval::rootInterval(17);
    checkDifferentDivisions(failures, root);
    checkSharedBoundary(failures, root);
    checkDeepNesting(failures, root);
    checkNonuniform(failures, root);
    checkIntervalLimits(failures, root);
    return failures;
}
} // namespace derivean::simulation::test
