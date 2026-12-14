#pragma once
#include "calculation-execution/schema/ExecutionAttempt.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "refinement-execution/schema/RefinementBindings.hpp"

namespace derivean::engine::planetRun {
struct PlanetBindings : refinement::RefinementBindings {
    decltype(PlanetMaterial::value) material;
    decltype(PlanetGravity::value) gravity;

    PlanetBindings(std::shared_ptr<const physical::RefinementParameters> parameters,
                   refinement::RefinementLimits limits)
        : RefinementBindings{std::move(parameters), limits} {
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

namespace derivean::engine::execution {
template <> inline constexpr bool hasSpatialFieldProjection<planetRun::PlanetGraph, planetRun::PlanetBindings> = true;
} // namespace derivean::engine::execution
