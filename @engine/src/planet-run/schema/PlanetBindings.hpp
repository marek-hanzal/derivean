#pragma once
#include "calculation-execution/schema/Activation.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/SpatialFieldProjectionFor.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <memory>
#include <stop_token>
#include <string>
#include <type_traits>
#include <vector>

namespace derivean::engine::planetRun {
struct PlanetBindings {
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<PlanetGraph, PlanetBindings>;

    std::stop_token cancellation{};
    std::shared_ptr<const std::vector<simulation::thermodynamics::ThermodynamicState>> material{};
    std::shared_ptr<const simulation::gravity::GravityMechanics> mechanics{};

    template <class Continuation>
    std::expected<CommittedFields, std::string> read(std::type_identity<CommittedFields>,
                                                     const execution::WorkingState<Continuation>& state,
                                                     const execution::Occurrence&) const {
        if (!state.matter || !state.matter->fields) {
            return std::unexpected("Planet step requires committed material fields");
        }
        return CommittedFields{state.matter->fields};
    }

    template <class Continuation>
    std::expected<StepCancellation, std::string> read(std::type_identity<StepCancellation>,
                                                      const execution::WorkingState<Continuation>&,
                                                      const execution::Occurrence&) const {
        return StepCancellation{cancellation};
    }

    std::expected<void, std::string> validateFrame(const simulation::time::PhysicalInterval& interval,
                                                   const std::vector<execution::Activation>& roots) const;

    std::expected<void, std::string> validateBase(const world::MatterView& base) const;

    std::expected<bool, execution::ExecutionFailure> repair(const execution::detail::ExecutionGroup<PlanetGraph>&,
                                                            const world::MatterView&, world::MatterView&,
                                                            execution::ExecutionCounts&) {
        return false;
    }

    void setPendingIntervals(std::size_t) {
    }

    [[nodiscard]] std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const {
        constexpr std::uint64_t evaluationLimit = 64;
        return counts.evaluations < evaluationLimit ? evaluationLimit - counts.evaluations : 0;
    }

    template <class Continuation>
    std::expected<void, std::string> validate(const execution::WorkingState<Continuation>& before,
                                              const execution::WorkingState<Continuation>& after) const {
        if (!before.matter || !after.matter || !after.matter->fields) {
            return std::unexpected("Planet step lost its material inventory");
        }
        if (!material || !mechanics || !mechanics->field) {
            return std::unexpected("Planet step did not populate thermodynamic and gravitational state");
        }
        const auto pointCount = after.matter->fields->volumeCubicMeters.size();
        if (material->size() != pointCount || mechanics->volumes.size() != pointCount ||
            mechanics->field->fields != after.matter->fields) {
            return std::unexpected("Planet step columns do not match the candidate material fields");
        }
        return {};
    }

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts& counts) const;

    template <class Output, class Continuation>
    std::expected<void, std::string> apply(const Output& output, const world::MatterView&,
                                           execution::WorkingState<Continuation>&, execution::ExecutionCounts&) {
        if constexpr (std::same_as<Output, RecoveredMaterial>) {
            if (!output.value) {
                return std::unexpected("Missing recovered thermodynamic states");
            }
            material = output.value;
        } else if constexpr (std::same_as<Output, ComputedGravityMechanics>) {
            if (!output.value) {
                return std::unexpected("Missing gravitational mechanics");
            }
            mechanics = output.value;
        }
        return {};
    }
};
} // namespace derivean::engine::planetRun
