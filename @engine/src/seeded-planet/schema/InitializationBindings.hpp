#pragma once
#include "initial-planet/fn/InitializePlanet.hpp"
#include "seeded-planet/fn/RecoverMaterial.hpp"
#include "seeded-planet/fn/Redistribute.hpp"
#include "seeded-planet/fn/VerifyGravity.hpp"
#include "seeded-planet/schema/Initialization.hpp"

namespace derivean::engine::seededPlanet {
// The original radial graph reads the original S07 input. Only its converged projection is extended.
template <class Queue> struct InitializationBindings {
    using State = hydrostatic::InitializationBindings::State;

    InitializationBindings(simulation::hydrostatic::RadialInput input, Queue& workers, Initialization& output,
                           std::stop_token cancellation = {})
        : radial{std::move(input), output.surfaceRefinements, output.emptyMarginMeters,
                 output.maximumRelativeForceResidual},
          queue(workers), destination(output) {
        radial.cancellation = std::move(cancellation);
    }

    auto read(std::type_identity<hydrostatic::binding::Initial> input, const State& state,
              const execution::Occurrence& occurrence) const {
        return radial.read(input, state, occurrence);
    }

    auto apply(const hydrostatic::binding::Convergence& convergence, State& state,
               const execution::Occurrence& occurrence) const {
        return radial.apply(convergence, state, occurrence);
    }

    auto validate(const State& before, const State& candidate) const {
        return radial.validate(before, candidate);
    }

    world::SpatialLayout initialLayout() const {
        return radial.initialLayout();
    }

    std::expected<void, std::string> apply(const hydrostatic::binding::Next& next, State& state,
                                           const execution::Occurrence& occurrence) const {
        if (auto projected = radial.apply(next, state, occurrence); !projected) {
            return projected;
        }
        // Unpublished source columns have no S01 successor number. Only S03 commits and indexes the final points.
        auto source = world::assembleMaterialFields(state.points, 0);
        if (!source) {
            return std::unexpected(std::move(source.error()));
        }
        const auto& result = radial.result;
        auto material = recoverMaterial(**source, result.layerByPoint, queue);
        if (!material) {
            return std::unexpected("Before exchange. " + material.error());
        }
        if (auto valid = radial.validateProjection(*source, *material); !valid) {
            return valid;
        }
        auto scenario = initialPlanet::verifyScenario(destination.parameters, **source, radial.input.inventory,
                                                      result.radial, result.balance.mechanics.potentialEnergyJoules);
        if (!scenario) {
            return std::unexpected(std::move(scenario.error()));
        }
        if (auto settled = redistribute(state.points, **source, *material, destination.settings); !settled) {
            return settled;
        }
        original = std::move(*source);
        return {};
    }

    std::expected<void, std::string> validateInitialMatter(const world::MatterView& matter) {
        auto& result = radial.result;
        auto& source = result.balance.mechanics;
        if (!original || !source.field || source.field->fields != original ||
            source.volumes.size() != original->extents.size()) {
            return std::unexpected("Missing S05 mechanics for the verified S07 projection");
        }
        if (auto valid = simulation::initialMixing::verify(*original, *matter->fields); !valid) {
            return valid;
        }
        auto material = recoverMaterial(*matter->fields, result.layerByPoint, queue);
        if (!material) {
            return std::unexpected("After exchange. " + material.error());
        }
        auto field = simulation::gravity::assembleGravityField(matter->fields);
        if (!field) {
            return std::unexpected(std::move(field.error()));
        }
        if (auto valid = verifyGravitySources(*source.field, **field); !valid) {
            return valid;
        }
        destination.material = std::move(*material);
        destination.layerByPoint = std::move(result.layerByPoint);
        destination.mechanics = {std::move(*field), std::move(source.volumes), source.potentialEnergyJoules};
        return {};
    }

  private:
    // Only the validated radial solve in this attempt can supply the mechanics. Never accept them from a caller.
    hydrostatic::InitializationBindings radial;
    Queue& queue;
    Initialization& destination;
    mutable std::shared_ptr<const world::MaterialFields> original;
};
} // namespace derivean::engine::seededPlanet
