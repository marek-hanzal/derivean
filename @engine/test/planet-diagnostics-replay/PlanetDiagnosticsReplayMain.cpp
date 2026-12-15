#include "CheckDiagnosticInventory.hpp"
#include "motion-replay/Replay.hpp"
#include "planet-restart/FinalIntervalControl.hpp"
#include <chrono>
#include <cstdio>

namespace derivean::engine::test::planetDiagnosticsReplay {
namespace {
using namespace motionReplay;

void checkDiagnostics() {
    const auto start = std::chrono::steady_clock::now();
    const auto baseline = serialRoute();
    const auto middle = std::chrono::steady_clock::now();
    const auto observed = observeSingles();
    const auto end = std::chrono::steady_clock::now();
    const std::chrono::duration<double> referenceSeconds = middle - start;
    const std::chrono::duration<double> observedSeconds = end - middle;
    std::printf("S09j | serial %.6f s, observed with inventory checks %.6f s\n", referenceSeconds.count(),
                observedSeconds.count());
    checkUnrelatedColumns(*observed.front().snapshot, *baseline.front().snapshot);
    for (unsigned step = 0; step <= 6; ++step) {
        compareBoundary(*baseline.at(step).snapshot, *observed.at(step).snapshot, std::format("step {}", step),
                        step ? BoundaryScope::interval : BoundaryScope::instant);
    }

    WorkQueue queue{2};
    auto deep = restore(observed.at(5));
    advance(deep, queue);
    compareBoundary(*baseline.back().snapshot, *deep.snapshot, "restored Deep Time continuation");

    const auto dayRoute = [&](const Route& route, bool monitor) {
        auto status = planetRestart::finalIntervalControl(route.at(4));
        if (monitor) {
            status = restore(status);
        }
        advance(status, queue);
        const auto finalDeep = status.snapshot;
        advance(status, queue, {}, true);
        require(status.snapshot->sample->matter == finalDeep->sample->matter, "Day Time lost the final matter");
        const ExactSeconds tick{1, 128};
        advance(status, queue, tick);
        const auto first = status;
        if (monitor) {
            readRepeatedly(*status.snapshot);
        }
        advance(status, queue, tick);
        return std::pair{first, status};
    };
    const auto control = dayRoute(baseline, false);
    const auto monitored = dayRoute(observed, true);
    compareBoundary(*control.first.snapshot, *monitored.first.snapshot, "Day Time tick 1");
    compareBoundary(*control.second.snapshot, *monitored.second.snapshot, "Day Time tick 2");
    checkDayContinuation(monitored.first, *control.second.snapshot);
}
} // namespace
} // namespace derivean::engine::test::planetDiagnosticsReplay

int main() try {
    derivean::engine::test::planetDiagnosticsReplay::checkDiagnostics();
    std::puts("S09j | serial, passive reads, interval receipts, restoration and continuation PASS");
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09j planet diagnostics failed | %s\n", failure.what());
    return 1;
}
