#pragma once
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermodynamic-graph/fn/PointBalance.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <variant>

namespace derivean::engine::test::hydrostaticControl {
using namespace simulation::graph;
using namespace simulation::thermal;
namespace clock = simulation::time;
namespace interval = simulation::interval;
using Context = Field<"source", Quantity::context, Scope::interval, Origin::committed>;
using Destination = Field<"destination", Quantity::change, Scope::region, Origin::committed>;
using Pulse = Field<"pulse", Quantity::internalEnergy, Scope::point, Origin::committed>;

// A prescribed redistribution at the end of one interval. No flux on subsequent intervals.
inline PointTransfers prescribe(const Context& context, const Destination& destination, const Pulse& pulse,
                                const BeforeTransfer& initial) {
    PointTransfers requests;
    if (pulse.value != 0) {
        const auto source = context.value.area;
        const auto target = destination.value.area;
        if (initial.value->at(source).temperatureKelvin != initial.value->at(target).temperatureKelvin) {
            throw std::runtime_error("imposed heat transfer must start from equal temperatures");
        }
        requests.value.push_back({1, destination.value.position, source, target, {{}, pulse.value}});
    }
    return requests;
}

using HeatGraph = Graph<Source<Context>, Source<Destination>, Source<Pulse>, Source<PointLaws>, Source<PointStocks>,
                        Source<OccupiedVolumes>, InitialNode, Node<"redistribute", "thermodynamics", prescribe>,
                        BalanceNode, SettledNode>;

struct HeatBindings {
    using State = execution::WorkingState<std::monostate>;
    clock::PhysicalInterval physical;
    std::size_t recipient;
    double joules;
    PointLaws laws{{simulation::thermodynamics::ironLaw()}};

    template <class Input>
    std::expected<Input, std::string> read(std::type_identity<Input>, const State& state,
                                           const execution::Occurrence& occurrence) const {
        if constexpr (std::same_as<Input, Context>) {
            return Context{{occurrence.area, occurrence.interval,
                            clock::physicalInterval(physical, occurrence.interval).value(), 0}};
        } else if constexpr (std::same_as<Input, Destination>) {
            return Destination{{recipient, interval::bindPosition(occurrence.interval, {1, 1}).value()}};
        } else if constexpr (std::same_as<Input, Pulse>) {
            return Pulse{joules};
        } else if constexpr (std::same_as<Input, PointStocks>) {
            return pointStocks(state.points);
        } else if constexpr (std::same_as<Input, OccupiedVolumes>) {
            return occupiedVolumes(state.points);
        } else {
            static_assert(std::same_as<Input, PointLaws>);
            return laws;
        }
    }

    std::expected<void, std::string> apply(const auto& output, State& target, const execution::Occurrence&) const {
        if constexpr (std::same_as<std::remove_cvref_t<decltype(output)>, PointSettlement>) {
            return projectSettlement(output, target.points);
        }
        return {};
    }

    std::expected<void, std::string> validate(const State&, const State& candidate) const {
        return validateCandidate(laws, candidate.points);
    }
};
} // namespace derivean::engine::test::hydrostaticControl
