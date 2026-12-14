#include "AdaptiveChecks.hpp"
#include "AdaptiveExecution.hpp"

#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::adaptive {
Store::Sample laneSample(world::MatterView matter) {
    const auto time = clock::enterDayTime(clock::deepTimeBoundary(1, 1).value()).value();
    return {std::move(matter), time, {37, 41}};
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive

namespace derivean::engine::test::spatialAccuracy {
bool checkAdaptiveExecution() try {
    adaptive::checkRepairOrders();
    adaptive::checkRejectionAndLateWork();
    adaptive::checkNeighborRead();
    adaptive::checkRetainedDetail();
    adaptive::checkEquivalentRequests();
    adaptive::checkSubstepRepair();
    adaptive::checkSubstepStateBudget();
    std::puts("S09e adaptive | repair order, rollback, replay, neighborhood and retained detail PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09e adaptive failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
