#include "SimulationTestSupport.hpp"
#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include "calculation-quantities/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"

namespace derivean::simulation::test {
namespace {
using namespace graph;
using Context = Field<"context", Quantity::context, Scope::interval, Origin::committed>;
using Stocks = Field<"stocks", Quantity::transferStocks, Scope::region, Origin::committed>;
using RequestPort = Request<"draw", Stocks>;
using Decision = Field<"action", Quantity::decision, Scope::interval>;
using Changes = Field<"arrivals", Quantity::changes, Scope::region>;
using Settlement = Field<"settled", Quantity::settlement, Scope::region>;
using Energy = Field<"read", Quantity::internalEnergy, Scope::region>;

auto propose(const Context& context) {
    RequestPort request;
    Changes changes;
    const auto& input = context.value;
    const auto middle = interval::bindPosition(input.interval, {1, 2}).value();
    // This control requests whole milliseconds. Compare the duration in exact seconds.
    const time::ExactSeconds maximumDuration{static_cast<std::uint64_t>(input.requestedAccuracy), 1000};
    if (input.physicalInterval.durationSeconds > maximumDuration) {
        return std::tuple{request, changes, Decision{{CalculationAction::split, middle}}};
    }
    const auto end = interval::bindPosition(input.interval, {1, 1}).value();
    request.value = {{1, middle, input.area, 5, {{}, 4}}, {2, end, input.area, 5, {{}, 1}}};
    changes.value = {{5, middle}, {5, end}};
    return std::tuple{request, changes, Decision{}};
}

Settlement account(const RequestPort& request, const Stocks& stocks) {
    return {transfer::resolveTransfers(stocks.value, request.value).value()};
}

Energy read(const Settlement& result) {
    return {result.value.stocks.at(1).amount.internalEnergyJoules};
}

using Branch = Node<"propose", "source", propose>;
using Joint = Balance<"balance", "source", account, Stocks>;
using Receiver = Node<"receive", "sink", read>;
using Route = Wake<Changes, "sink">;
using TransferGraph =
    Graph<Source<Context>, Source<Stocks>, Branch, Joint, Publish<Settlement>, Publish<Changes>, Route, Receiver>;
using Reversed =
    Graph<Receiver, Route, Publish<Changes>, Publish<Settlement>, Joint, Branch, Source<Stocks>, Source<Context>>;
static_assert(TransferGraph::plan == Reversed::plan);
static_assert(TransferGraph::plan.wakes.size() == 1);
static_assert(TransferGraph::plan.fields[TransferGraph::plan.wakes.front().change].quantity == Quantity::changes);
static_assert(std::same_as<TransferGraph::Operation<1>, Joint>);
static_assert(TransferGraph::plan.fields[TransferGraph::outputFields<0>[0]].stock ==
              TransferGraph::plan.nodes[1].stock);
static_assert(TransferGraph::plan.fields[TransferGraph::outputFields<0>[1]].shape == Shape::locations);
static_assert(TransferGraph::plan.fields[TransferGraph::outputFields<0>[2]].shape == Shape::decision);
static_assert(TransferGraph::plan.inputs[1].field == TransferGraph::outputFields<0>[0]);
static_assert(TransferGraph::plan.inputs[2].field == TransferGraph::plan.nodes[1].stock);

Settlement unbound() {
    return {};
}

using Other = Field<"other", Quantity::transferStocks, Scope::region, Origin::committed>;

Energy wrongStock(const Other&, const Request<"draw", Other>&) {
    return {};
}

auto twice(const Stocks&, const RequestPort&) {
    return std::tuple{Settlement{}, Field<"twice", Quantity::settlement, Scope::region>{}};
}

static_assert(diagnose<Node<"unbound", "source", unbound>>() ==
              Diagnostic{Problem::missingBalance, "unbound", "settled"});
static_assert(diagnose<Source<Stocks>, Source<Context>, Branch>() ==
              Diagnostic{Problem::missingBalance, "propose", "draw"});
static_assert(
    diagnose<Source<Stocks>, Source<Other>, Source<Context>, Branch, Balance<"spend", "source", wrongStock, Other>>() ==
    Diagnostic{Problem::invalidStock, "spend", "draw"});
static_assert(diagnose<Source<Stocks>, Source<Context>, Branch, Balance<"spend", "source", twice, Stocks>>() ==
              Diagnostic{Problem::duplicateBalance, "spend", "twice"});
} // namespace

int checkTransferPorts() {
    int failures = 0;
    const auto root = interval::rootInterval(11);
    const Context context{{3, root, {time::ExactSeconds{1, 10}, time::ExactSeconds{1, 8}}, 125}};
    const auto [requests, changes, decision] = TransferGraph::evaluate<"propose">(context);
    requireSimulationCondition(failures,
                               decision.value.action == CalculationAction::accept && changes.value.size() == 2 &&
                                   changes.value[0].area == 5 && changes.value[1].area == 5 &&
                                   changes.value[0].position.coordinate == interval::LocalCoordinate{1, 2} &&
                                   changes.value[1].position.coordinate == interval::LocalCoordinate{1, 1},
                               "One typed Wake route carries two positions in the assigned interval");
    const Stocks stocks{{{3, {{{1, 1}}, 7}}, {5, {{{1, 1}}, 0}}}};
    const auto accepted = TransferGraph::Operation<1>::calculate(requests, stocks);
    requireSimulationCondition(
        failures,
        TransferGraph::evaluate<"receive">(accepted).value == 5 && accepted.value.approved.size() == 2 &&
            stocks.value[0].amount.internalEnergyJoules == 7,
        "Compiled transfer balance sends 5 J through the published settlement without changing its inputs");
    auto refined = context;
    refined.value.requestedAccuracy = 62;
    const auto [pending, deferred, split] = TransferGraph::evaluate<"propose">(refined);
    requireSimulationCondition(failures,
                               pending.value.empty() && deferred.value.empty() &&
                                   split.value.action == CalculationAction::split && split.value.position &&
                                   split.value.position->interval == root &&
                                   split.value.position->coordinate == interval::LocalCoordinate{1, 2},
                               "A tighter bound requests subdivision with no proposals or wakes");
    return failures;
}
} // namespace derivean::simulation::test
