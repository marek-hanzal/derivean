#pragma once
#include "EventContinuation.hpp"
#include "EventMatter.hpp"
#include "EventTrace.hpp"
#include "ShortEventGraph.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::engine::test::samples {
using EventState = execution::WorkingState<EventContinuation>;

inline std::uint64_t layerOf(const world::MaterialPointInput& point) {
    return world::volumeBounds(point.extent).upperMeters.coordinateZ <= eventLayers.front().upperMeters.coordinateZ
               ? lowerArea
               : upperArea;
}

inline Stocks layerStocks(const EventState& state) {
    Stocks stocks{{{lowerArea, {}}, {upperArea, {}}}};
    std::array<world::CompensatedSum, 2> energies{};
    for (auto& stock : stocks.value) {
        stock.amount.components = {{0, 0}, {1, 0}};
    }
    for (const auto& point : state.points) {
        auto& stock = stocks.value.at(layerOf(point) - 1);
        for (const auto& component : point.components) {
            stock.amount.components.at(component.component).kilograms += component.kilograms;
        }
        world::accumulate(energies.at(stock.area - 1), point.internalEnergyJoules);
        stock.amount.momentumKilogramMetersPerSecond =
            world::addVectors(stock.amount.momentumKilogramMetersPerSecond, point.momentumKilogramMetersPerSecond);
    }
    for (auto& stock : stocks.value) {
        stock.amount.internalEnergyJoules = world::combined(energies.at(stock.area - 1));
    }
    return stocks;
}

struct EventBindings {
    clock::PhysicalInterval physical;
    EventTrace& trace;
    interval::Interval root;

    template <typename Input>
    std::expected<Input, std::string> read(std::type_identity<Input>, const EventState& state,
                                           const execution::Occurrence& occurrence) const {
        const auto& continuation = state.continuation;
        if constexpr (std::same_as<Input, Context>) {
            auto range = clock::physicalInterval(physical, occurrence.interval);
            if (!range) {
                return std::unexpected("invalid event interval");
            }
            range->beginSeconds -= continuation.originSeconds;
            return Context{{occurrence.area, occurrence.interval, *range, 0}};
        } else if constexpr (std::same_as<Input, Sample>) {
            return Sample{{occurrence.area,
                           root,
                           {physical.beginSeconds - continuation.originSeconds, physical.durationSeconds},
                           0}};
        } else if constexpr (std::same_as<Input, Stocks>) {
            return layerStocks(state);
        } else if constexpr (std::same_as<Input, Pulse>) {
            return Pulse{continuation.pulseJoules};
        } else if constexpr (std::same_as<Input, Received>) {
            return Received{continuation.receivedJoules};
        } else if constexpr (std::same_as<Input, Pending>) {
            return Pending{continuation.pendingJoules};
        } else {
            static_assert(std::same_as<Input, NoFeedback>);
            return NoFeedback{0};
        }
    }

    void woke(const execution::Occurrence&, const execution::Occurrence& target,
              const interval::IntervalPosition& transferred) const {
        trace.wakes.emplace_back(target.area, interval::positionIdentity(transferred).value().coordinate);
    }

    void observe(const ObservationTime& field, const execution::Occurrence&) const {
        trace.horizons.push_back(interval::positionIdentity(field.value).value().coordinate);
    }

    void observe(const AlertEnergy& field, const execution::Occurrence&) const {
        trace.alerts.push_back(field.value);
    }

    void observe(const Observed& field, const execution::Occurrence& occurrence) const {
        trace.forecasts.emplace_back(occurrence, field.value);
    }

    void observe(const Decision<"receiverResolution">& field, const execution::Occurrence& occurrence) const {
        trace.receivers.push_back(occurrence);
        if (field.value.action == CalculationAction::split) {
            trace.receiverCuts.push_back(occurrence);
        }
    }

    void observe(const Energy<"independentResult">&, const execution::Occurrence& occurrence) const {
        trace.independentPasses.push_back(occurrence);
    }

    template <typename Output>
    std::expected<void, std::string> apply(const Output& output, EventState& state,
                                           const execution::Occurrence& occurrence) const {
        if constexpr (std::same_as<Output, Settlement>) {
            const auto& stocks = output.value.stocks;
            for (auto& point : state.points) {
                const auto& layer = amountAt(stocks, layerOf(point));
                // Six equal-volume, equal-mass points in each S01 layer.
                point.internalEnergyJoules = layer.internalEnergyJoules / 6;
            }
            trace.sentJoules += approvedJoules(output, lowerArea);
            trace.returnedJoules += approvedJoules(output, upperArea);
            const auto range = clock::physicalInterval(physical, occurrence.interval).value();
            const auto end = range.beginSeconds - state.continuation.originSeconds + range.durationSeconds;
            trace.boundaries.push_back({end.convert_to<double>(), amountAt(stocks, lowerArea).internalEnergyJoules,
                                        amountAt(stocks, upperArea).internalEnergyJoules, trace.sentJoules,
                                        trace.returnedJoules, state.continuation.pendingJoules});
        } else if constexpr (std::same_as<Output, NextReceived>) {
            state.continuation.receivedJoules = output.value;
        } else if constexpr (std::same_as<Output, NextPending>) {
            state.continuation.pendingJoules = output.value;
            trace.boundaries.back().pendingJoules = output.value;
        } else if constexpr (std::same_as<Output, Energy<"independentResult">>) {
            state.continuation.independentIntegralJoules += output.value;
        } else if constexpr (std::same_as<Output, AlertEnergy>) {
            state.continuation.alertJoules += output.value;
        } else if constexpr (std::same_as<Output, Observed>) {
            trace.acceptedForecasts.emplace_back(occurrence, output.value);
        }
        return {};
    }

    std::expected<void, std::string> validate(const EventState& before, const EventState& after) const {
        const auto initial = layerStocks(before);
        const auto result = layerStocks(after);
        for (std::size_t index = 0; index < result.value.size(); ++index) {
            const auto& original = initial.value[index].amount;
            const auto& final = result.value[index].amount;
            if (final.components != original.components ||
                final.momentumKilogramMetersPerSecond != original.momentumKilogramMetersPerSecond ||
                final.internalEnergyJoules < 0) {
                return std::unexpected("event changed a component, momentum or overdrew energy");
            }
        }
        const auto total = [](const Stocks& layers) {
            return layers.value.front().amount.internalEnergyJoules + layers.value.back().amount.internalEnergyJoules;
        };
        if (total(initial) != total(result) || after.continuation.pendingJoules < 0) {
            return std::unexpected("event energy or remaining return out of balance");
        }
        return {};
    }
};
} // namespace derivean::engine::test::samples
