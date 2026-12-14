#pragma once
#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/fn/RouteChanges.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <concepts>
#include <expected>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace derivean::engine::refinement {
namespace physical = simulation::refinement;

struct RefinementBindings {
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
    std::expected<void, std::string> apply(const Output& output, execution::WorkingState<Continuation>& state,
                                           const execution::Occurrence&) const {
        if constexpr (std::same_as<Output, physical::SettlementOutput>) {
            return applySettlement(output, state.matter);
        }
        return {};
    }

    std::expected<void, std::string> applySettlement(const physical::SettlementOutput& output,
                                                     world::MatterView& matter) const;

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts& counts) const;

    std::expected<void, std::string> recordProjection(const world::MatterView& before, const world::MatterView& after,
                                                      execution::ExecutionCounts& counts);

    std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const;

    template <class Continuation>
    std::expected<bool, execution::ExecutionFailure> repair(
        const execution::detail::ExecutionGroup<physical::RefinementGraph>& group,
        execution::WorkingState<Continuation>& state, execution::ExecutionCounts& counts) {
        using Graph = physical::RefinementGraph;
        constexpr auto planField = simulation::graph::detail::findField(Graph::plan, "selectedRefinements");
        constexpr auto settlementField = simulation::graph::detail::findField(Graph::plan, "settledRefinementFluxes");
        constexpr auto fluxField = simulation::graph::detail::findField(Graph::plan, "proposedRefinementFluxes");
        constexpr auto planner = Graph::plan.fields[planField].producer;
        constexpr auto fluxProducer = Graph::plan.fields[fluxField].producer;
        constexpr auto settlement = Graph::plan.fields[settlementField].producer;
        if (!group.complete[planner] || !group.complete[fluxProducer] || group.complete[settlement]) {
            return false;
        }
        const auto& output = execution::detail::outputAt<planField>(group.results);
        if (!output.value) {
            return execution::detail::reject(group.occurrences[planner], output.value.error());
        }
        const auto& flux = execution::detail::outputAt<fluxField>(group.results);
        auto repaired = repairPlan(**output.value, flux.value ? flux.value->get() : nullptr, state.matter, counts);
        if (!repaired) {
            return execution::detail::reject(group.occurrences[planner], repaired.error());
        }
        return *repaired;
    }

    std::expected<bool, std::string> repairPlan(const physical::RefinementPlan& plan,
                                                const physical::RefinementFluxBatch* flux, world::MatterView& matter,
                                                execution::ExecutionCounts& counts);
    std::expected<void, std::string> rememberDeferrals(const physical::RefinementPlan& plan,
                                                       execution::ExecutionCounts& counts);
};
} // namespace derivean::engine::refinement
