#pragma once
#include "CycleGraph.hpp"
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <format>
#include <limits>
#include <variant>

namespace derivean::engine::test::cycle {
using State = execution::WorkingState<std::monostate>;

struct CycleBindings {
    PointLaws laws;
    clock::PhysicalInterval physical;
    double pulseJoules;
    double extraJoules;
    std::optional<world::ComponentMass>& observation;
    bool invalidateProjection = false;

    template <class Input>
    std::expected<Input, std::string> read(std::type_identity<Input>, const State& state,
                                           const execution::Occurrence& occurrence) const {
        if constexpr (std::same_as<Input, Context>) {
            auto interval = clock::physicalInterval(physical, occurrence.interval);
            if (!interval) {
                return std::unexpected("cannot map thermal interval to sample time");
            }
            return Context{{occurrence.area, occurrence.interval, *interval, 0}};
        } else if constexpr (std::same_as<Input, PointLaws>) {
            return laws;
        } else if constexpr (std::same_as<Input, PointStocks>) {
            return pointStocks(state.points);
        } else if constexpr (std::same_as<Input, OccupiedVolumes>) {
            return occupiedVolumes(state.points);
        } else if constexpr (std::same_as<Input, Pulse>) {
            return Pulse{pulseJoules};
        } else {
            static_assert(std::same_as<Input, ExtraHeat>);
            return ExtraHeat{extraJoules};
        }
    }

    void observe(const Liquid& result, const execution::Occurrence&) const {
        observation = result.value;
    }

    std::expected<void, std::string> apply(const auto& output, State& candidate, const execution::Occurrence&) const {
        if constexpr (std::same_as<std::remove_cvref_t<decltype(output)>, PointSettlement>) {
            if (auto result = projectSettlement(output, candidate.points); !result) {
                return result;
            }
            if (invalidateProjection) {
                candidate.points.back().components.front().component = std::numeric_limits<std::uint32_t>::max();
            }
        }
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& candidate) const {
        if (auto result = validateCandidate(laws, candidate.points); !result) {
            return result;
        }
        for (std::size_t point = 0; point < before.points.size(); ++point) {
            const auto& initial = before.points[point];
            const auto& settled = candidate.points.at(point);
            const auto change = point < firstHeatedPoint ? -pulseJoules : point < firstCoverPoint ? pulseJoules : 0;
            if (initial.extent.cornersMeters != settled.extent.cornersMeters ||
                initial.components != settled.components ||
                initial.momentumKilogramMetersPerSecond != settled.momentumKilogramMetersPerSecond ||
                initial.internalEnergyJoules + change != settled.internalEnergyJoules) {
                return std::unexpected(std::format("unexpected thermal projection at point {}", point));
            }
        }
        return {};
    }
};
} // namespace derivean::engine::test::cycle
