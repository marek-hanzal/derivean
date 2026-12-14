#pragma once
#include "calculation-execution/schema/SpatialFieldProjectionFor.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "planet-run/schema/PlanetDerivation.hpp"
#include "refinement-execution/fn/RepairRefinement.hpp"
#include "refinement-execution/schema/RefinementBindings.hpp"

namespace derivean::engine::planetRun {
struct PlanetBindings {
  private:
    refinement::RefinementBindings refinementBinding;
    const PlanetDerivation derivation;

  public:
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<PlanetGraph, PlanetBindings>;

    decltype(PlanetMaterial::value) material;
    decltype(PlanetGravity::value) gravity;

    PlanetBindings(std::shared_ptr<const physical::RefinementParameters> parameters,
                   refinement::RefinementLimits limits, PlanetDerivation inputs)
        : refinementBinding{std::move(parameters), limits}, derivation{std::move(inputs)} {
    }

    template <class Input, class Continuation>
    auto read(std::type_identity<Input> input, const execution::WorkingState<Continuation>& state,
              const execution::Occurrence& occurrence) const
        -> decltype(refinementBinding.read(input, state, occurrence)) {
        return refinementBinding.read(input, state, occurrence);
    }

    std::expected<PlanetSourceInput, std::string> read(std::type_identity<PlanetSourceInput>, const auto&,
                                                       const execution::Occurrence&) const {
        return PlanetSourceInput{derivation.source};
    }

    std::expected<PlanetLayerInput, std::string> read(std::type_identity<PlanetLayerInput>, const auto&,
                                                      const execution::Occurrence&) const {
        return PlanetLayerInput{derivation.layerByPoint};
    }

    std::expected<PlanetBindingEnergyInput, std::string> read(std::type_identity<PlanetBindingEnergyInput>, const auto&,
                                                              const execution::Occurrence&) const {
        return PlanetBindingEnergyInput{derivation.bindingEnergyJoules};
    }

    std::expected<PlanetCancellationInput, std::string> read(std::type_identity<PlanetCancellationInput>, const auto&,
                                                             const execution::Occurrence&) const {
        return PlanetCancellationInput{derivation.cancellation};
    }

    std::expected<void, std::string> validateBase(const world::MatterView& base) const {
        if (!derivation.source || derivation.source != base) {
            return std::unexpected("Planet derivation source does not match the leased matter");
        }
        return refinementBinding.validateBase(base);
    }

    std::expected<void, std::string> validateFrame(const simulation::time::PhysicalInterval& interval,
                                                   const std::vector<execution::Activation>& roots) const {
        return refinementBinding.validateFrame(interval, roots);
    }

    std::expected<void, std::string> validate(const auto& before, const auto& after) const {
        return refinementBinding.validate(before, after);
    }

    std::expected<bool, execution::ExecutionFailure> repair(const execution::detail::ExecutionGroup<PlanetGraph>& group,
                                                            const world::MatterView& base, world::MatterView& matter,
                                                            execution::ExecutionCounts& counts) {
        return refinementBinding.repair(group, base, matter, counts);
    }

    void setPendingIntervals(std::size_t pendingIntervals) {
        refinementBinding.setPendingIntervals(pendingIntervals);
    }

    std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const {
        return refinementBinding.evaluationsRemaining(counts);
    }

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts& counts) const {
        return refinementBinding.preparePublication(base, candidate, counts);
    }

    template <class Output, class Continuation>
    std::expected<void, std::string> apply(const Output& output, const world::MatterView& base,
                                           execution::WorkingState<Continuation>& state,
                                           execution::ExecutionCounts& counts) {
        if constexpr (std::same_as<Output, PlanetMaterial>) {
            if (static_cast<bool>(output.value) != (state.matter != base) ||
                (output.value && output.value->size() != state.matter->fields->extents.size())) {
                return std::unexpected("S04 material recovery disagrees with the refined inventory");
            }
            material = output.value;
            return {};
        } else if constexpr (std::same_as<Output, PlanetGravity>) {
            if (static_cast<bool>(output.value) != (state.matter != base) ||
                (output.value && (!output.value->field || output.value->field->fields != state.matter->fields))) {
                return std::unexpected("S05 gravity recovery disagrees with the refined inventory");
            }
            gravity = output.value;
            return {};
        } else {
            return refinementBinding.apply(output, base, state, counts);
        }
    }
};
} // namespace derivean::engine::planetRun
