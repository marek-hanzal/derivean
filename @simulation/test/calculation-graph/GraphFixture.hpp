#pragma once
#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include <algorithm>

namespace derivean::simulation::test::fixture {
using namespace graph;

using Stock = Field<"stock", Quantity::componentMass, Scope::point, Origin::committed>;
using Signal = Field<"signal", Quantity::componentMass, Scope::point, Origin::committed>;
using East = Request<"east", Stock>;
using West = Request<"west", Stock>;
using Total = Field<"total", Quantity::requestedMass, Scope::point>;
using Initial = Field<"initial", Quantity::requestedMass, Scope::point>;
using Previous = Field<"previous", Quantity::requestedMass, Scope::point, Origin::previous>;
using Next = Field<"next", Quantity::requestedMass, Scope::point>;
using Limit = Field<"limit", Quantity::requestedMass, Scope::point>;

// Independent control for port ordering. The graph never allocates or spends the stock.
inline East proposeEast(const Stock& stock) {
    return {{12, 14, {stock.value.component, 5}}};
}

inline West proposeWest(const Stock& stock) {
    return {{12, 10, {stock.value.component, 2}}};
}

inline std::tuple<Total, Initial> combined(const Stock& stock, const West& west, const East& east) {
    const double requestedKilograms = west.value.amount.kilograms + east.value.amount.kilograms;
    return {Total{requestedKilograms}, Initial{std::min(stock.value.kilograms, requestedKilograms)}};
}

inline Limit readLimit(const Signal& signal) {
    return {signal.value.kilograms};
}

inline Next refine(const Previous& previous, const Limit& limit) {
    return {std::min(previous.value, limit.value)};
}

using EastBranch = Node<"eastBranch", "offers", proposeEast>;
using WestBranch = Node<"westBranch", "offers", proposeWest>;
using LimitBranch = Node<"readLimit", "bounds", readLimit>;
using Collect = Balance<"combine", "offers", combined, Stock>;
using Refine = Node<"adjust", "bounds", refine>;
using Feedback = Iteration<Previous, Initial, Next>;
} // namespace derivean::simulation::test::fixture
