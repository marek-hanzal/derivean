#pragma once
#include "calculation-execution/schema/SpatialFieldProjectionFor.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "planet-run/schema/PlanetDerivation.hpp"
#include "refinement-execution/schema/RefinementBindings.hpp"

namespace derivean::engine::planetRun {
struct PlanetBindings : refinement::RefinementBindings {
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<PlanetGraph, PlanetBindings>;

    const PlanetDerivation derivation;
    decltype(PlanetMaterial::value) material;
    decltype(PlanetGravity::value) gravity;

    PlanetBindings(std::shared_ptr<const physical::RefinementParameters> parameters,
                   refinement::RefinementLimits limits, PlanetDerivation inputs)
        : RefinementBindings{std::move(parameters), limits}, derivation{std::move(inputs)} {
    }

    using RefinementBindings::read;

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
        return RefinementBindings::validateBase(base);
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
            return RefinementBindings::apply(output, base, state, counts);
        }
    }
};
} // namespace derivean::engine::planetRun
