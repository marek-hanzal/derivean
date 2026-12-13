#pragma once

#include "calculation-graph/fn/CompileGraph.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <stdexcept>
#include <tuple>

namespace derivean::application::test::layers {
using namespace simulation::graph;

template <Name name> using Mixture = Field<name, Quantity::components, Scope::volume, Origin::committed>;
template <Name name> using Mass = Field<name, Quantity::componentMass, Scope::volume>;
template <Name name, Origin origin = Origin::intermediate>
using Energy = Field<name, Quantity::internalEnergy, Scope::volume, origin>;
template <Name name, Origin origin = Origin::intermediate>
using Momentum = Field<name, Quantity::momentum, Scope::volume, origin>;

using LowerMixture = Mixture<"lower.components">;
using LowerEnergy = Energy<"lower.internalEnergyJoules", Origin::committed>;
using LowerMomentum = Momentum<"lower.momentumKilogramMetersPerSecond", Origin::committed>;
using UpperMixture = Mixture<"upper.components">;
using UpperEnergy = Energy<"upper.internalEnergyJoules", Origin::committed>;
using UpperMomentum = Momentum<"upper.momentumKilogramMetersPerSecond", Origin::committed>;
using Stock = Mass<"lowerA">;

inline world::ComponentMass component(const std::vector<world::ComponentMass>& mixture, std::uint32_t key) {
    const auto found = std::ranges::find(mixture, key, &world::ComponentMass::component);
    if (found == mixture.end() || mixture.size() != 2) {
        throw std::runtime_error("expected the two-component control mixture");
    }
    return *found;
}

inline auto readLower(const LowerMixture& mixture, const LowerEnergy& energy, const LowerMomentum& momentum) {
    return std::tuple{Stock{component(mixture.value, 0)}, Mass<"lowerB">{component(mixture.value, 1)},
                      Energy<"lowerEnergy">{energy.value}, Momentum<"lowerMomentum">{momentum.value}};
}

inline auto readUpper(const UpperMixture& mixture, const UpperEnergy& energy, const UpperMomentum& momentum) {
    return std::tuple{Mass<"upperA">{component(mixture.value, 0)}, Mass<"upperB">{component(mixture.value, 1)},
                      Energy<"upperEnergy">{energy.value}, Momentum<"upperMomentum">{momentum.value}};
}

inline auto sumLayers(const Stock& lowerA, const Mass<"lowerB">& lowerB, const Energy<"lowerEnergy">& lowerEnergy,
                      const Momentum<"lowerMomentum">& lowerMomentum, const Mass<"upperA">& upperA,
                      const Mass<"upperB">& upperB, const Energy<"upperEnergy">& upperEnergy,
                      const Momentum<"upperMomentum">& upperMomentum) {
    return std::tuple{Mass<"totalA">{{0, lowerA.value.kilograms + upperA.value.kilograms}},
                      Mass<"totalB">{{1, lowerB.value.kilograms + upperB.value.kilograms}},
                      Energy<"totalEnergy">{lowerEnergy.value + upperEnergy.value},
                      Momentum<"totalMomentum">{world::addVectors(lowerMomentum.value, upperMomentum.value)}};
}

using FirstRequest = Request<"firstTransfer", Stock>;
using SecondRequest = Request<"secondTransfer", Stock>;

inline FirstRequest requestFirst(const Stock& available) {
    return {{1, 2, {available.value.component, 400}}};
}

inline SecondRequest requestSecond(const Stock& available) {
    return {{1, 3, {available.value.component, 300}}};
}

inline auto collect(const Stock& available, const FirstRequest& first, const SecondRequest& second) {
    if (first.value.source != 1 || second.value.source != 1 || first.value.recipient != 2 ||
        second.value.recipient != 3 || first.value.amount.component != available.value.component ||
        second.value.amount.component != available.value.component) {
        throw std::runtime_error("lost lower-layer transfer source, recipient or component");
    }
    return std::tuple{Mass<"available">{available.value},
                      Field<"requested", Quantity::requestedMass, Scope::volume>{first.value.amount.kilograms +
                                                                                 second.value.amount.kilograms}};
}

using Control =
    Graph<Source<LowerMixture>, Source<LowerEnergy>, Source<LowerMomentum>, Source<UpperMixture>, Source<UpperEnergy>,
          Source<UpperMomentum>, Node<"lower", "layers", readLower>, Node<"upper", "layers", readUpper>,
          Node<"total", "layers", sumLayers>, Publish<Stock>, Node<"first", "transfers", requestFirst>,
          Node<"second", "transfers", requestSecond>, Balance<"collect", "transfers", collect, Stock>>;

template <typename... Declarations> consteval bool sameReversedPlan(Graph<Declarations...>) {
    return []<std::size_t... indices>(std::index_sequence<indices...>) {
        using Reverse = Graph<std::tuple_element_t<sizeof...(indices) - indices - 1, std::tuple<Declarations...>>...>;
        return Reverse::plan == Graph<Declarations...>::plan;
    }(std::index_sequence_for<Declarations...>{});
}

// Direct calls test the calculations. Independently check the edges handed to the executor.
consteval auto inputsFrom(std::string_view consumer, std::string_view producer = {}) {
    constexpr auto& plan = Control::plan;
    return std::ranges::count_if(plan.inputs, [&](const PlannedInput& input) {
        const auto& field = plan.fields.at(input.field);
        if (plan.nodes.at(input.node).name != consumer) {
            return false;
        }
        if (producer.empty()) {
            return field.origin == Origin::committed && field.producer == noIndex;
        }
        return field.producer != noIndex && plan.nodes.at(field.producer).name == producer;
    });
}

static_assert(sameReversedPlan(Control{}));
static_assert(inputsFrom("lower") == 3 && inputsFrom("upper") == 3);
static_assert(inputsFrom("total", "lower") == 4 && inputsFrom("total", "upper") == 4);
static_assert(inputsFrom("collect", "lower") == 1 && inputsFrom("collect", "first") == 1 &&
              inputsFrom("collect", "second") == 1);
} // namespace derivean::application::test::layers
