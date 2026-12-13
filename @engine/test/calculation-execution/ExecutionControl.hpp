#pragma once
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "matter/ControlVolumes.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <latch>
#include <stdexcept>

namespace derivean::engine::test::control {
using namespace simulation::graph;
namespace interval = simulation::interval;
namespace chronology = simulation::time;
using Context = Field<"context", Quantity::context, Scope::interval, Origin::committed>;
template <Name name, Origin origin = Origin::intermediate>
using Energy = Field<name, Quantity::internalEnergy, Scope::region, origin>;
using Initial = Energy<"initial", Origin::committed>;
using Previous = Energy<"previous", Origin::previous>;
using Next = Energy<"next">;
using TransferValue = Energy<"transfer">;
using SeparateValue = Energy<"separate">;
using Decision = Field<"decision", Quantity::decision, Scope::interval>;

inline auto propose(const Context& context, const Previous& previous) {
    Decision decision{};
    const auto& range = context.value.physicalInterval;
    if (range.durationSeconds == 2) {
        decision.value = {CalculationAction::split, interval::bindPosition(context.value.interval, {1, 2}).value()};
    } else if (previous.value == 0) {
        decision.value = {CalculationAction::repeat};
    }
    return std::tuple{TransferValue{previous.value == 0 ? 9.0 : previous.value}, Next{2}, decision};
}

inline SeparateValue independent(const Context&) {
    return {3};
}

using Control = Graph<Source<Context>, Source<Initial>, Node<"propose", "paired", propose>,
                      Node<"separate", "outside", independent>, Iteration<Previous, Initial, Next>>;

struct Memory {
    double pendingJoules = 8;
    double separateJoules = 0;
    bool operator==(const Memory&) const = default;
};

using Store = execution::SampleStore<chronology::SampleTime, Memory>;
using State = execution::WorkingState<Memory>;

inline Store::Sample initialSample() {
    auto points = simulation::test::separatedLayers();
    for (auto& point : points) {
        point.internalEnergyJoules = 100;
    }
    world::MatterView matter;
    simulation::commitMatter(matter, points, simulation::test::controlLayout).value();
    const auto time = chronology::enterDayTime(chronology::deepTimeBoundary(1, 1).value()).value();
    return {matter, time, {}};
}

struct Gate {
    std::latch started{1};
    std::latch resume{1};
};

struct Trace {
    std::vector<double> trials;
    std::size_t independentCalls = 0;
};

struct ControlBindings {
    chronology::PhysicalInterval physical;
    Trace& trace;
    bool breakBalance = false;
    Gate* gate = nullptr;
    bool rejectProjection = false;

    template <class Input>
    std::expected<Input, std::string> read(std::type_identity<Input>, const State&,
                                           const execution::Occurrence& occurrence) const {
        if constexpr (std::same_as<Input, Initial>) {
            return Initial{0};
        } else {
            static_assert(std::same_as<Input, Context>);
            if (gate && occurrence.area == 1 && occurrence.generation == 1) {
                gate->started.count_down();
                gate->resume.wait();
            }
            return Context{{occurrence.area, occurrence.interval,
                            chronology::physicalInterval(physical, occurrence.interval).value(), 0}};
        }
    }

    void observe(const TransferValue& value, const execution::Occurrence&) const {
        trace.trials.push_back(value.value);
    }

    void observe(const SeparateValue&, const execution::Occurrence&) const {
        ++trace.independentCalls;
    }

    template <class Output>
    std::expected<void, std::string> apply(const Output& output, State& state, const execution::Occurrence&) const {
        if constexpr (std::same_as<Output, TransferValue>) {
            state.points.at(0).internalEnergyJoules -= output.value;
            state.points.at(1).internalEnergyJoules += output.value;
            state.continuation.pendingJoules -= output.value;
            if (rejectProjection && state.continuation.pendingJoules == 4) {
                return std::unexpected("cannot project second half");
            }
            if (breakBalance && (state.continuation.pendingJoules == 4 || state.continuation.pendingJoules == 14)) {
                state.points.at(1).internalEnergyJoules += 1;
            }
        } else if constexpr (std::same_as<Output, SeparateValue>) {
            state.points.at(2).internalEnergyJoules -= output.value;
            state.points.at(3).internalEnergyJoules += output.value;
            state.continuation.separateJoules += output.value;
        }
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& after) const {
        const auto energy = [](const auto& state) {
            double sum = 0;
            for (const auto& point : state.points) {
                sum += point.internalEnergyJoules;
            }
            return sum;
        };
        if (energy(before) != energy(after)) {
            return std::unexpected("energy imbalance");
        }
        return {};
    }
};

inline auto controlAttempt(Store& store, const Store::View& base, Trace& trace, bool breakBalance = false,
                           Gate* gate = nullptr, execution::ExecutionLimits limits = {2, 1}) {
    const auto prepared = chronology::prepareDayTimeSample(base->time, 2).value();
    const auto interval = interval::rootInterval(base->matter->fields->revision);
    return execution::beginSample<Control>(store, base, prepared,
                                           ControlBindings{prepared.physical, trace, breakBalance, gate},
                                           {{1, "paired", 1, interval}, {2, "outside", 2, interval}}, limits);
}
} // namespace derivean::engine::test::control
