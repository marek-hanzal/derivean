#pragma once
#include "calculation-execution/schema/Activation.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/SpatialFieldProjectionFor.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "matter-refinement/schema/MatterPartitionChange.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace derivean::engine::refinement {
namespace physical = simulation::refinement;

struct RefinementBindings {
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<physical::RefinementGraph, RefinementBindings>;

    std::shared_ptr<const physical::RefinementParameters> parameters;
    RefinementLimits limits;
    std::vector<RefinementDeferral> deferred{};
    std::uint64_t deferralBytes = 0;

    template <class Continuation>
    std::expected<physical::MatterInput, std::string> read(std::type_identity<physical::MatterInput>,
                                                           const execution::WorkingState<Continuation>& state,
                                                           const execution::Occurrence&) const {
        return physical::MatterInput{state.matter};
    }

    std::expected<physical::IntervalInput, std::string> read(std::type_identity<physical::IntervalInput>, const auto&,
                                                             const execution::Occurrence& occurrence) const {
        return readInterval(occurrence);
    }

    std::expected<physical::ParametersInput, std::string> read(std::type_identity<physical::ParametersInput>,
                                                               const auto&, const execution::Occurrence&) const {
        return physical::ParametersInput{parameters};
    }

    std::expected<physical::IntervalInput, std::string> readInterval(const execution::Occurrence& occurrence) const;

    std::expected<void, std::string> validateBase(const world::MatterView& base) const;
    std::expected<void, std::string> validateFrame(const simulation::time::PhysicalInterval& physicalInterval,
                                                   const std::vector<execution::Activation>& roots) const;

    std::expected<void, std::string> validate(const auto& before, const auto& after) const {
        if (!after.matter || !after.points.empty() ||
            after.matter->fields->revision != before.matter->fields->revision) {
            return std::unexpected("invalid refinement interval projection");
        }
        return {};
    }

    template <class Output, class Continuation>
    std::expected<void, std::string> apply(const Output& output, const world::MatterView& base,
                                           execution::WorkingState<Continuation>& state,
                                           execution::ExecutionCounts& counts) {
        if constexpr (std::same_as<Output, physical::SettlementOutput>) {
            return applySettlement(output, base, state.matter, counts);
        }
        return {};
    }

    std::expected<void, std::string> applySettlement(const physical::SettlementOutput& output,
                                                     const world::MatterView& base, world::MatterView& matter,
                                                     execution::ExecutionCounts& counts);

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts& counts) const;

    bool recordFootprint(std::uint64_t materialBytes, execution::ExecutionCounts& counts) const;

    void setPendingIntervals(std::size_t pendingIntervals);

    std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const;

    template <class Graph>
    std::expected<bool, execution::ExecutionFailure> repair(
        const execution::detail::ExecutionGroup<Graph>& group, const world::MatterView& base, world::MatterView& matter,
        execution::ExecutionCounts& counts, std::vector<world::MatterPartitionChange>* changes = nullptr);

    std::expected<bool, std::string> repairPlan(const physical::RefinementPlan& plan,
                                                const physical::RefinementFluxBatch* flux,
                                                const simulation::interval::IntervalPosition* cut,
                                                const world::MatterView& base, world::MatterView& matter,
                                                execution::ExecutionCounts& counts,
                                                std::vector<world::MatterPartitionChange>* changes = nullptr);
    std::expected<void, std::string> rememberDeferrals(const physical::RefinementPlan& plan,
                                                       const world::MatterView& base,
                                                       execution::ExecutionCounts& counts);
};
} // namespace derivean::engine::refinement
