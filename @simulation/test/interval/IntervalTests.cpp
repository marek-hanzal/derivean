#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"

namespace derivean::simulation::test {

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
    return failures;
}

} // namespace derivean::simulation::test
