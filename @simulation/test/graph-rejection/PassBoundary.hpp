#pragma once
#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include "interval/fn/Intervals.hpp"
#include <algorithm>
#include <tuple>

namespace derivean::simulation::test::boundary {
using namespace graph;

using Initial = Field<"initial", Quantity::internalEnergy, Scope::region, Origin::committed>;
using Previous = Field<"previous", Quantity::internalEnergy, Scope::region, Origin::previous>;
using Available = Field<"available", Quantity::internalEnergy, Scope::region, Origin::committed>;
using Offered = Field<"offered", Quantity::internalEnergy, Scope::region>;
using Next = Field<"next", Quantity::internalEnergy, Scope::region>;
using Arrival = Field<"arrival", Quantity::intervalPosition, Scope::interval, Origin::committed>;
using Local = Field<"local", Quantity::localCoordinate, Scope::interval>;
using Forward = Field<"forward", Quantity::change, Scope::region>;
using Backward = Field<"backward", Quantity::change, Scope::region>;

inline constexpr std::uint64_t firstArea = 17;
inline constexpr std::uint64_t secondArea = 29;

// Pass a candidate bound through both areas. No energy changes hands in this control.
template <typename Input> std::tuple<Offered, Forward, Local> offer(const Input& input, const Arrival& arrival) {
    return {Offered{input.value}, Forward{{secondArea, arrival.value}}, Local{arrival.value.coordinate}};
}

inline std::tuple<Next, Backward> reply(const Offered& offered, const Available& available, const Arrival& arrival) {
    return {Next{std::min(offered.value, available.value)}, Backward{{firstArea, arrival.value}}};
}

template <typename Input> using Offer = Node<"offer", "first", offer<Input>>;
using Reply = Node<"reply", "second", reply>;
using Repeat = Iteration<Previous, Initial, Next>;
using WakeSecond = Wake<Forward, "second">;
using WakeFirst = Wake<Backward, "first">;

template <template <typename...> typename Build, typename Input, typename WakeTarget, typename... ExtraEntries>
using Pass = Build<Source<Initial>, Source<Available>, Source<Arrival>, Offer<Input>, Reply, Publish<Offered>,
                   Publish<Forward>, Publish<Backward>, Publish<Next>, WakeTarget, WakeFirst, ExtraEntries...>;

template <template <typename...> typename Build> using Feedback = Pass<Build, Previous, WakeSecond, Repeat>;
using Control = Feedback<Graph>;

void checkWakePositions(int& failures);
} // namespace derivean::simulation::test::boundary
