#include "CompletionOrder.hpp"
#include "Expect.hpp"
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test {
namespace {
using namespace samples;
using namespace simulation::graph;
using simulation::time::ExactSeconds;

auto sendAfterSplit(const Context& context) {
    Decision<"split"> decision;
    Onset changes;
    const auto& range = context.value.physicalInterval;
    if (range.beginSeconds == 0) {
        const ExactSeconds quarter{1, 4};
        if (range.durationSeconds > quarter) {
            decision.value = {CalculationAction::split, cutAt(context, quarter)};
        } else {
            changes.value.push_back({upperArea, cutAt(context, 0)});
        }
    }
    return std::tuple{changes, decision};
}

Energy<"control"> unrelated(const Context&) {
    return {0};
}

template <Name neighbor>
using WakeFrame = Graph<Source<Context>, Node<"control", neighbor, unrelated>, Node<"send", "sender", sendAfterSplit>,
                        Publish<Onset>, Wake<Onset, "receiver">, Node<"integrate", "receiver", independent>>;

// The common first quarter hides a wrong choice of frame. Only the remaining interval exposes it.
template <Name neighbor> void checkFrame(OrderedBatches& queue, bool shortSender, bool explicitReceiver) {
    EventStore store{startEvent(firstDay())};
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, 1).value();
    const auto root = interval::rootInterval(base->matter->fields->revision);
    const auto half = interval::intervalPart(root, 0, 2).value();
    const auto& sender = shortSender ? half : root;
    const auto& other = shortSender ? root : half;
    std::vector<execution::Activation> roots{{1, "sender", lowerArea, sender},
                                             {1, std::string(neighbor.view()), 3, other}};
    if (explicitReceiver) {
        roots.push_back({1, "receiver", upperArea, root, true});
    }
    EventTrace trace;
    auto attempt = execution::beginSample<WakeFrame<neighbor>>(
        store, base, prepared, EventBindings{prepared.physical, trace, root}, std::move(roots));
    requireCommitted(execution::executeSample(attempt, queue));
    const auto& passes = trace.independentPasses;
    require(trace.wakes.size() == 1 && trace.wakes.front().first == upperArea && passes.size() == 2 &&
                passes.front().arrivals.size() == 1 &&
                passes.front().arrivals.front().coordinate == interval::LocalCoordinate{0, 1} &&
                passes.back().arrivals.empty(),
            "a single wake at the origin must activate the receiver across the cut");
    const auto first = simulation::time::physicalInterval(prepared.physical, passes.front().interval).value();
    const auto second = simulation::time::physicalInterval(prepared.physical, passes.back().interval).value();
    const ExactSeconds quarter{1, 4};
    const ExactSeconds duration = shortSender && !explicitReceiver ? ExactSeconds{1, 2} : ExactSeconds{1};
    const auto integral = store.read()->continuation.independentIntegralJoules;
    require(first.beginSeconds == prepared.physical.beginSeconds && first.durationSeconds == quarter &&
                second.beginSeconds == first.beginSeconds + quarter && second.durationSeconds == duration - quarter &&
                integral == duration.convert_to<double>(),
            std::format("{} receiver, neighbor {}, sender {} s, integrated {} J over {} + {} s at 1 W, expected {} J "
                        "over 1/4 + {} s",
                        explicitReceiver ? "explicit" : "automatic", neighbor.view(), shortSender ? "1/2" : "1",
                        integral, first.durationSeconds.str(), second.durationSeconds.str(), duration.str(),
                        (duration - quarter).str()));
}
} // namespace

void checkWakeFrames() {
    for (const auto threads : {1U, 4U}) {
        WorkQueue workers{threads};
        for (const auto order : {CompletionOrder::forward, CompletionOrder::reverse, CompletionOrder::unrestricted}) {
            OrderedBatches queue{workers, order};
            for (const auto shortSender : {false, true}) {
                for (const auto explicitReceiver : {false, true}) {
                    checkFrame<"alpha">(queue, shortSender, explicitReceiver);
                    checkFrame<"zeta">(queue, shortSender, explicitReceiver);
                }
            }
        }
    }
}
} // namespace derivean::engine::test
