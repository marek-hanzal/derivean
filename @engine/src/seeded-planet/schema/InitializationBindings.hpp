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
    hydrostatic::InitializationBindings radial;
    Queue& queue;
    Initialization& destination;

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
        return redistribute(state.points, **source, *material, destination.settings);
    }

    std::expected<void, std::string> validateInitialMatter(const world::MatterView& matter) {
        auto& result = radial.result;
        const auto& source = result.balance.mechanics;
        if (auto valid = simulation::initialMixing::verify(*source.field->fields, *matter->fields); !valid) {
            return valid;
        }
        auto material = recoverMaterial(*matter->fields, result.layerByPoint, queue);
        if (!material) {
            return std::unexpected("After exchange. " + material.error());
        }
        auto mechanics = verifyGravity(source, matter->fields);
        if (!mechanics) {
            return std::unexpected(std::move(mechanics.error()));
        }
        destination.material = std::move(*material);
        destination.layerByPoint = std::move(result.layerByPoint);
        destination.mechanics = std::move(*mechanics);
        return {};
    }
};
} // namespace derivean::engine::seededPlanet
