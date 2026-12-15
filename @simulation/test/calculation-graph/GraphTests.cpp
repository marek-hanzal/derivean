#include "calculation-quantities/fn/PlanetaryGraph.hpp"

#include "GraphFixture.hpp"
#include "SimulationTestSupport.hpp"
#include <cstdio>

namespace derivean::simulation::test::customDomain {
enum class QuantityKind : std::uint8_t { signal };
enum class ShapeKind : std::uint8_t { scalar };
} // namespace derivean::simulation::test::customDomain

template <>
struct derivean::core::graph::QuantityTraits<derivean::simulation::test::customDomain::QuantityKind>
    : derivean::core::graph::DefaultQuantityTraits<derivean::simulation::test::customDomain::QuantityKind,
                                                   derivean::simulation::test::customDomain::ShapeKind> {
    template <derivean::simulation::test::customDomain::QuantityKind> static consteval auto measure() {
        return Measurement<double, derivean::simulation::test::customDomain::ShapeKind>{
            "1", derivean::simulation::test::customDomain::ShapeKind::scalar};
    }
};

namespace derivean::simulation::test {
namespace {
using namespace fixture;

using CustomInput = core::graph::Field<"input", customDomain::QuantityKind::signal, core::graph::Scope::point,
                                       core::graph::Origin::committed>;
using CustomOutput = core::graph::Field<"output", customDomain::QuantityKind::signal, core::graph::Scope::point>;

constexpr CustomOutput doubleSignal(const CustomInput& input) noexcept {
    return {2.0 * input.value};
}

using CustomDomainGraph =
    core::graph::Graph<core::graph::Source<CustomInput>, core::graph::Node<"doubleSignal", "custom", doubleSignal>>;
static_assert(CustomDomainGraph::plan.nodes.size() == 1U);
static_assert(CustomDomainGraph::evaluate<"doubleSignal">(CustomInput{3.5}).value == 7.0);

using Coordinate = Field<"coordinate", Quantity::localCoordinate, Scope::interval>;
using BoundPosition = Field<"bound", Quantity::intervalPosition, Scope::interval>;
using Change = Field<"change", Quantity::change, Scope::region>;
static_assert(std::is_same_v<decltype(Coordinate::value), interval::LocalCoordinate>);
static_assert(std::is_same_v<decltype(BoundPosition::value), interval::IntervalPosition>);
static_assert(std::is_same_v<decltype(Change::value.position), interval::IntervalPosition>);

using Control = Graph<Source<Stock>, Source<Signal>, Feedback, WestBranch, Refine, Collect, Publish<Initial>,
                      EastBranch, LimitBranch>;
using Reverse = Graph<LimitBranch, EastBranch, Publish<Initial>, Collect, Refine, WestBranch, Feedback, Source<Signal>,
                      Source<Stock>>;

constexpr auto& plan = Control::plan;
static_assert(plan == Reverse::plan);
static_assert(std::is_same_v<Control::Operation<3>, Collect>);
static_assert(std::is_same_v<Reverse::Operation<3>, Collect>);
static_assert(Control::outputFields<3> == std::array<std::uint32_t, 2>{7, 1});
static_assert(Control::outputFields<4> == std::array<std::uint32_t, 1>{3});
static_assert(std::is_const_v<std::remove_reference_t<decltype(plan)>>);

// Verify every binding against independently indexed nodes and fields, including parameter order.
constexpr std::array expectedNodes{PlannedNode{"eastBranch", "offers", 0}, PlannedNode{"readLimit", "bounds", 0},
                                   PlannedNode{"westBranch", "offers", 0}, PlannedNode{"combine", "offers", 1, 6},
                                   PlannedNode{"adjust", "bounds", 2}};
constexpr std::array expectedInputs{PlannedInput{0, 6}, PlannedInput{1, 5}, PlannedInput{2, 6}, PlannedInput{3, 6},
                                    PlannedInput{3, 8}, PlannedInput{3, 0}, PlannedInput{4, 4}, PlannedInput{4, 2}};
constexpr std::array expectedFields{
    PlannedField{"east", "kg", Quantity::requestedMass, Shape::transfer, Scope::point, Origin::proposal, 0, 6},
    PlannedField{"initial", "kg", Quantity::requestedMass, Shape::scalar, Scope::point, Origin::intermediate, 3,
                 noIndex, true},
    PlannedField{"limit", "kg", Quantity::requestedMass, Shape::scalar, Scope::point, Origin::intermediate, 1},
    PlannedField{"next", "kg", Quantity::requestedMass, Shape::scalar, Scope::point, Origin::intermediate, 4},
    PlannedField{"previous", "kg", Quantity::requestedMass, Shape::scalar, Scope::point, Origin::previous},
    PlannedField{"signal", "kg", Quantity::componentMass, Shape::component, Scope::point, Origin::committed},
    PlannedField{"stock", "kg", Quantity::componentMass, Shape::component, Scope::point, Origin::committed},
    PlannedField{"total", "kg", Quantity::requestedMass, Shape::scalar, Scope::point, Origin::intermediate, 3},
    PlannedField{"west", "kg", Quantity::requestedMass, Shape::transfer, Scope::point, Origin::proposal, 2, 6}};

void checkStructure(int& failures) {
    requireSimulationCondition(failures, plan.nodes == expectedNodes,
                               "three independent branches, joint balance, then first iteration");
    requireSimulationCondition(failures, plan.fields == expectedFields,
                               "every typed field keeps origin, visibility, owner and stock");
    requireSimulationCondition(failures, plan.inputs == expectedInputs,
                               "west precedes east in balance inputs regardless of producer order");
    requireSimulationCondition(failures, plan.iterations == std::array{PlannedIteration{4, 1, 3}},
                               "previous is seeded by the balance and later supplied by adjust");
    requireSimulationCondition(failures, plan.wakes.empty(), "an iteration alone cannot wake a region");
    if (currentTest.verbose) {
        std::printf("Graph | %zu nodes, %zu inputs, %zu fields, %zu iterations, %zu wakes, %zu bytes\n",
                    plan.nodes.size(), plan.inputs.size(), plan.fields.size(), plan.iterations.size(),
                    plan.wakes.size(), sizeof(plan));
    }
}

void checkOperations(int& failures) {
    const Stock stock{{19, 6}};
    const auto east = Control::evaluate<"eastBranch">(stock);
    const auto west = Control::evaluate<"westBranch">(stock);
    const auto [total, initial] = Control::Operation<3>::calculate(stock, west, east);
    requireSimulationCondition(failures,
                               east.value.source == 12 && west.value.source == 12 && east.value.recipient == 14 &&
                                   west.value.recipient == 10 && east.value.amount == world::ComponentMass{19, 5} &&
                                   west.value.amount == world::ComponentMass{19, 2},
                               "transfer endpoints stay paired with component 19 and distinct amounts");
    requireSimulationCondition(failures, total.value == 7 && initial.value == 6 && stock.value.kilograms == 6,
                               "requests of 5 and 2 kg total exactly 7 kg against an unchanged 6 kg");
    const auto first =
        Control::evaluate<"adjust">(Previous{initial.value}, Control::evaluate<"readLimit">(Signal{{19, 4}}));
    const auto repeated =
        Reverse::evaluate<"adjust">(Previous{first.value}, Reverse::evaluate<"readLimit">(Signal{{19, 9}}));
    requireSimulationCondition(failures, first.value == 4 && repeated.value == 4,
                               "limits of 4 and 9 kg preserve the previous 4 kg result on repetition");
}
} // namespace

int runCalculationGraphTests() {
    int failures = 0;
    checkStructure(failures);
    checkOperations(failures);
    return failures;
}
} // namespace derivean::simulation::test
