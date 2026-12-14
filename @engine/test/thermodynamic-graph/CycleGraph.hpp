#pragma once
#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "thermodynamic-graph/fn/PointBalance.hpp"
#include <cmath>
#include <stdexcept>

namespace derivean::engine::test::cycle {
using namespace simulation::graph;
using namespace simulation::thermal;
namespace material = simulation::thermodynamics;
namespace clock = simulation::time;
namespace interval = simulation::interval;
namespace transfer = simulation::transfer;

inline constexpr std::size_t pointsPerLayer = 6;
inline constexpr std::size_t firstHeatedPoint = pointsPerLayer;
inline constexpr std::size_t firstCoverPoint = 2 * pointsPerLayer;
using Context = Field<"context", Quantity::context, Scope::interval, Origin::committed>;
using Pulse = Field<"pointEnergyChange", Quantity::internalEnergy, Scope::point, Origin::committed>;
using ExtraHeat = Field<"coverEnergyChange", Quantity::internalEnergy, Scope::point, Origin::committed>;
using Liquid = Field<"observedLiquid", Quantity::componentMass, Scope::point>;

// Imposed changes at the end of one physical second, with no transfer across the empty gap between pulses.
inline PointTransfers prescribe(const Context& context, const BeforeTransfer& initial, const Pulse& pulse,
                                const ExtraHeat& extra) {
    if (context.value.physicalInterval.durationSeconds != 1 || !initial.value ||
        initial.value->size() != 3 * pointsPerLayer) {
        throw std::runtime_error("thermal control requires three complete layers and a one-second interval");
    }
    const auto position = interval::bindPosition(context.value.interval, {1, 1}).value();
    PointTransfers requests;
    for (std::size_t offset = 0; offset < pointsPerLayer; ++offset) {
        const auto target = firstHeatedPoint + offset;
        const auto source = pulse.value > 0 ? offset : target;
        const auto recipient = pulse.value > 0 ? target : offset;
        if (!(initial.value->at(source).temperatureKelvin > initial.value->at(recipient).temperatureKelvin)) {
            throw std::runtime_error("requested thermal pulse must start at the hotter point");
        }
        requests.value.push_back({offset, position, source, recipient, {{}, std::abs(pulse.value)}});
    }
    if (extra.value != 0) {
        requests.value.push_back(
            {pointsPerLayer, position, transfer::externalArea, firstCoverPoint, {{}, extra.value}});
    }
    return requests;
}

// Consume the accepted inventory and its new equilibrium together, before S03 projects any output.
inline Liquid observeLiquid(const AfterTransfer& after, const PointSettlement& settlement) {
    const auto& state = after.value->at(firstHeatedPoint);
    const auto& stock = settlement.value.stocks.at(firstHeatedPoint);
    const auto& phases = state.components.at(0);
    if (stock.area != firstHeatedPoint || phases.component != stock.amount.components.at(0).component ||
        state.internalEnergyJoules != stock.amount.internalEnergyJoules) {
        throw std::runtime_error("downstream read is not from the settlement");
    }
    return {{phases.component, phases.liquidMassKilograms}};
}

using CycleGraph =
    Graph<Source<Context>, Source<PointLaws>, Source<PointStocks>, Source<OccupiedVolumes>, Source<Pulse>,
          Source<ExtraHeat>, InitialNode, Node<"pulse", "thermodynamics", prescribe>, BalanceNode, SettledNode,
          Publish<AfterTransfer>, Publish<PointSettlement>, Node<"readLiquid", "observation", observeLiquid>>;
} // namespace derivean::engine::test::cycle
