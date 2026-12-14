#pragma once
#include "initial-planet/fn/InitializePlanet.hpp"
#include "seeded-planet/fn/Redistribute.hpp"
#include "seeded-planet/fn/VerifyGravity.hpp"
#include "seeded-planet/schema/Initialization.hpp"

namespace derivean::engine::seededPlanet {
// The dry graph verifies the private equilibrium before any region can propose a transfer.
template <class Queue> struct InitializationBindings {
    using State = typename initialPlanet::InitializationBindings<Queue>::State;

    InitializationBindings(simulation::hydrostatic::RadialInput input, Queue& workers, Initialization& output,
                           std::stop_token cancellation = {})
        : dry{std::move(input),         workers,
              output.parameters,        output.surfaceRefinements,
              output.emptyMarginMeters, output.maximumRelativeForceResidual,
              std::move(cancellation)},
          destination(output) {
    }

    auto read(std::type_identity<hydrostatic::binding::Initial> input, const State& state,
              const execution::Occurrence& occurrence) const {
        return dry.read(input, state, occurrence);
    }

    auto apply(const hydrostatic::binding::Convergence& convergence, State& state,
               const execution::Occurrence& occurrence) const {
        return dry.apply(convergence, state, occurrence);
    }

    auto validate(const State& before, const State& candidate) const {
        return dry.validate(before, candidate);
    }

    world::SpatialLayout initialLayout() const {
        return dry.initialLayout();
    }

    std::expected<void, std::string> apply(const hydrostatic::binding::Next& next, State& state,
                                           const execution::Occurrence& occurrence) const {
        if (auto projected = dry.apply(next, state, occurrence); !projected) {
            return projected;
        }
        // Unpublished source columns have no S01 successor number. Only S03 commits and indexes the final points.
        auto source = world::assembleMaterialFields(state.points, 0);
        if (!source) {
            return std::unexpected(std::move(source.error()));
        }
        if (auto valid = dry.verifySource(*source); !valid) {
            return valid;
        }
        if (auto settled = redistribute(state.points, **source, dry.result.material, destination.settings); !settled) {
            return settled;
        }
        original = std::move(*source);
        return {};
    }

    std::expected<void, std::string> validateInitialMatter(const world::MatterView& matter) {
        auto& result = dry.result;
        auto& source = result.balance.mechanics;
        if (!original || !source.field || source.field->fields != original ||
            source.volumes.size() != original->extents.size()) {
            return std::unexpected("Missing S05 mechanics for the verified S07 projection");
        }
        if (auto valid = simulation::initialMixing::verify(*original, *matter->fields); !valid) {
            return valid;
        }
        auto material = initialPlanet::recoverMaterial(*matter->fields, result.layerByPoint, dry.queue);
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
    initialPlanet::InitializationBindings<Queue> dry;
    Initialization& destination;
    mutable std::shared_ptr<const world::MaterialFields> original;
};
} // namespace derivean::engine::seededPlanet
