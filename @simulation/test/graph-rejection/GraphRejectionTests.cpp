#include "SimulationTestSupport.hpp"
#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include "graph-rejection/PassBoundary.hpp"
#include <algorithm>
#include <cstdio>
#include <string_view>
#include <tuple>

namespace derivean::simulation::test {
namespace {
using namespace boundary;

// A hard compiler error always fails the suite. Check the public plan independently of the reported cause.
template <typename... Entries> struct Candidate {
    static constexpr auto diagnostic = diagnose<Entries...>();
    static constexpr bool accepted = requires { Graph<Entries...>::plan; };
    static_assert(accepted == (diagnostic == Diagnostic{}));

    template <Problem reason, Name node, Name field> static void reject(const char* description) {
        static_assert(!accepted);
        static_assert(diagnostic == Diagnostic{reason, node.view(), field.view()});
        if (currentTest.verbose) {
            const auto binding = diagnostic.field.empty() ? std::string_view{"<unnamed>"} : diagnostic.field;
            std::printf("[graph] rejected %.*s / %.*s | %s\n", static_cast<int>(diagnostic.node.size()),
                        diagnostic.node.data(), static_cast<int>(binding.size()), binding.data(), description);
        }
    }
};

using Stock = Field<"stock", Quantity::componentMass, Scope::volume, Origin::committed>;
using Reading = Field<"reading", Quantity::componentMass, Scope::volume>;
using Demand = Field<"demand", Quantity::requestedMass, Scope::volume>;

template <typename Output> Output read(const Stock& stock) {
    return {stock.value};
}

std::tuple<Reading>& borrowResult() {
    static std::tuple<Reading> result;
    return result;
}

void sink(const Stock&) {
}

Reading withdraw(Stock& stock) {
    const auto reading = read<Reading>(stock);
    stock.value.kilograms = 0;
    return reading;
}

template <typename Input> Demand request(const Input& reading) {
    return {reading.value.kilograms};
}

using Supply = Source<Stock>;
using Reader = Node<"reader", "inventory", read<Reading>>;
template <typename Input> using Requester = Node<"requester", "consumer", request<Input>>;

void checkFields() {
    static_assert(Candidate<Supply, Reader>::accepted);
    Candidate<Reader>::reject<Problem::missingInput, "reader", "stock">("required input has no source");

    using Energy = Field<"stock", Quantity::internalEnergy, Scope::volume, Origin::committed>;
    using Requested = Field<"stock", Quantity::requestedMass, Scope::volume, Origin::committed>;
    using Point = Field<"stock", Quantity::componentMass, Scope::point, Origin::committed>;
    Candidate<Source<Energy>, Reader>::reject<Problem::incompatibleUnit, "reader", "stock">("J supplied for kg");
    Candidate<Source<Requested>, Reader>::reject<Problem::incompatibleQuantity, "reader", "stock">(
        "requested kg supplied as component kg");
    Candidate<Source<Point>, Reader>::reject<Problem::incompatibleScope, "reader", "stock">(
        "point mass supplied as volume mass");

    using SecondReader = Node<"secondReader", "inventory", read<Reading>>;
    using Writer = Node<"reader", "inventory", withdraw>;
    Candidate<SecondReader, Supply, Reader>::reject<Problem::ambiguousSource, "secondReader", "reading">(
        "two nodes produce the same field");
    Candidate<Supply, Writer>::reject<Problem::unauthorizedWrite, "reader", "stock">("mutable stock input");

    using NoOutput = Node<"sink", "inventory", sink>;
    Candidate<Supply, NoOutput>::reject<Problem::missingOutput, "sink", "">("void operation has no output");
    using Borrowed = Node<"reader", "inventory", borrowResult>;
    Candidate<Supply, Borrowed>::reject<Problem::unauthorizedWrite, "reader", "reading">(
        "returns a reference to the entire result tuple");

    using Committed = Field<"reading", Quantity::componentMass, Scope::volume, Origin::committed>;
    using Overwrite = Node<"reader", "inventory", read<Committed>>;
    Candidate<Supply, Overwrite>::reject<Problem::unauthorizedWrite, "reader", "reading">("writes a committed field");

    static_assert(Candidate<Supply, Reader, Publish<Reading>, Requester<Reading>>::accepted);
    Candidate<Supply, Reader, Publish<Reading>, Requester<Committed>>::reject<Problem::incompatibleOrigin, "requester",
                                                                              "reading">(
        "intermediate value supplied as committed");
    Candidate<Supply, Reader, Requester<Reading>>::reject<Problem::privateOutput, "requester", "reading">(
        "private field crosses subgraph boundary");
}

using Proposal = Request<"proposal", Stock>;
using Scalar = Field<"proposal", Quantity::requestedMass, Scope::volume, Origin::proposal>;

template <typename Output> Output propose(const Stock& stock) {
    return {{firstArea, secondArea, stock.value}};
}

Scalar omitEndpoints(const Stock& stock) {
    return {stock.value.kilograms};
}

template <typename Output, typename... Proposals> Output collect(const Stock& stock, const Proposals&... proposals) {
    return {std::min(stock.value.kilograms, (proposals.value.amount.kilograms + ...))};
}

using Claim = Request<"claim", Reading>;

Demand collectClaim(const Reading& available, const Claim& claim) {
    return {std::min(available.value.kilograms, claim.value.amount.kilograms)};
}

void checkStockVisibility() {
    // Sender reads only the committed source. Its request still names the other subgraph's derived stock.
    using Sender = Node<"send", "remote", propose<Claim>>;
    using Collector = Balance<"collect", "inventory", collectClaim, Reading>;
    Candidate<Supply, Reader, Sender, Publish<Claim>, Collector>::reject<Problem::privateOutput, "send", "reading">(
        "request refers to a private stock without reading it as input");
    static_assert(Candidate<Supply, Reader, Sender, Publish<Claim>, Collector, Publish<Reading>>::accepted);
}

void checkTransfers() {
    // The identical function is legal as Reader, but must never turn a malformed balance into an ordinary node.
    using Unnamed = Field<"", Quantity::componentMass, Scope::volume, Origin::committed>;
    using EmptyStock = Balance<"collect", "inventory", read<Reading>, Unnamed>;
    using AbsentStock = Balance<"collect", "inventory", read<Reading>, void>;
    Candidate<Supply, EmptyStock>::reject<Problem::missingStock, "collect", "">("balance declares an unnamed stock");
    Candidate<Supply, AbsentStock>::reject<Problem::missingStock, "collect", "">("balance declares void as stock");

    using Sender = Node<"send", "inventory", propose<Proposal>>;
    using Collector = Balance<"collect", "inventory", collect<Demand, Proposal>, Stock>;
    static_assert(Candidate<Supply, Sender, Collector>::accepted);
    using Unbound = Node<"send", "inventory", omitEndpoints>;
    Candidate<Supply, Unbound>::reject<Problem::invalidContribution, "send", "proposal">(
        "standalone scalar proposal bypasses the joint balance");
    Candidate<Supply, Unbound, Collector>::reject<Problem::incompatibleShape, "collect", "proposal">(
        "scalar requested mass lacks source and recipient");
    Candidate<Supply, Sender>::reject<Problem::missingBalance, "send", "proposal">("transfer has no joint balance");
    using OrdinaryReader = Node<"collect", "inventory", collect<Demand, Proposal>>;
    Candidate<Supply, Sender, OrdinaryReader>::reject<Problem::invalidContribution, "collect", "proposal">(
        "transfer goes to an ordinary node");
    using Repeated = Balance<"collect", "inventory", collect<Demand, Proposal, Proposal>, Stock>;
    Candidate<Supply, Sender, Repeated>::reject<Problem::duplicateInput, "collect", "proposal">(
        "same transfer counted twice");
    using OtherDemand = Field<"otherDemand", Quantity::requestedMass, Scope::volume>;
    using Other = Balance<"other", "inventory", collect<OtherDemand, Proposal>, Stock>;
    Candidate<Supply, Sender, Collector, Other>::reject<Problem::duplicateBalance, "other", "stock">(
        "two balances own one stock");
}

using Observation = Field<"observation", Quantity::internalEnergy, Scope::region>;

Observation observe(const Offered& offered) {
    return {offered.value};
}

void checkBoundaries() {
    static_assert(Feedback<Candidate>::accepted);
    using Unseeded = Iteration<Previous, void, Next>;
    Pass<Candidate, Previous, WakeSecond, Unseeded>::reject<Problem::missingInitial, "offer", "previous">(
        "iteration has no initial binding");
    Pass<Candidate, Previous, Wake<Local, "second">, Repeat>::reject<Problem::missingInterval, "offer", "local">(
        "wake carries a coordinate without its interval");
    static_assert(Pass<Candidate, Initial, WakeSecond>::accepted);
    Pass<Candidate, Next, WakeSecond>::reject<Problem::cycle, "offer", "next">(
        "both results depend on each other in one pass");

    // This consumer sorts ahead of the actual cycle but has no edge back to it.
    using Observer = Node<"audit", "first", observe>;
    static_assert(Pass<Candidate, Initial, WakeSecond, Observer>::accepted);
    Pass<Candidate, Next, WakeSecond, Observer>::reject<Problem::cycle, "offer", "next">(
        "the blocked audit is downstream of the cycle");
}

consteval bool hasWake(std::string_view change, std::size_t producer, std::string_view recipient) {
    constexpr auto& plan = Control::plan;
    for (const auto& wake : plan.wakes) {
        const auto& field = plan.fields.at(wake.change);
        if (field.name == change && field.producer == producer && wake.recipient == recipient) {
            return field.quantity == Quantity::change && field.scope == Scope::region && field.published;
        }
    }
    return false;
}

void checkFeedback(int& failures) {
    constexpr auto& plan = Control::plan;
    static_assert(plan.nodes.size() == 2 && plan.wakes.size() == 2 && plan.iterations.size() == 1);
    const auto& iteration = plan.iterations.front();
    requireSimulationCondition(failures,
                               plan.fields.at(iteration.initial).name == "initial" &&
                                   plan.fields.at(iteration.initial).origin == Origin::committed &&
                                   plan.fields.at(iteration.initial).producer == noIndex &&
                                   plan.fields.at(iteration.previous).name == "previous" &&
                                   plan.fields.at(iteration.previous).origin == Origin::previous &&
                                   plan.fields.at(iteration.previous).producer == noIndex &&
                                   plan.fields.at(iteration.next).name == "next" &&
                                   plan.fields.at(iteration.next).producer == 1,
                               "iteration begins at committed initial and feeds next back through previous");
    requireSimulationCondition(failures,
                               plan.nodes[0] == PlannedNode{"offer", "first", 0} &&
                                   plan.nodes[1] == PlannedNode{"reply", "second", 1} && plan.inputs.size() == 5 &&
                                   plan.inputs[0] == PlannedInput{0, iteration.previous} && plan.inputs[2].node == 1 &&
                                   plan.fields.at(plan.inputs[2].field).name == "offered" &&
                                   plan.fields.at(plan.inputs[2].field).producer == 0,
                               "only offered crosses to reply as a same-pass dependency");
    requireSimulationCondition(failures, hasWake("forward", 0, "second") && hasWake("backward", 1, "first"),
                               "offer wakes second and reply can wake first again");

    if (currentTest.verbose) {
        std::printf("[graph] feedback | %zu nodes, %zu inputs, %zu fields, %zu iteration, %zu wakes, %zu bytes\n",
                    plan.nodes.size(), plan.inputs.size(), plan.fields.size(), plan.iterations.size(),
                    plan.wakes.size(), sizeof(plan));
    }
}
} // namespace

int runGraphRejectionTests() {
    int failures = 0;
    checkFields();
    checkTransfers();
    checkStockVisibility();
    checkBoundaries();
    checkFeedback(failures);
    boundary::checkWakePositions(failures);
    return failures;
}
} // namespace derivean::simulation::test
