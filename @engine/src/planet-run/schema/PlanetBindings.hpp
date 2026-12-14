#pragma once
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

namespace derivean::engine::planetRun::binding {
struct PlanetBindings {
    using State = execution::WorkingState<std::monostate>;
    const Snapshot& base;
    simulation::time::PhysicalInterval physical;

    std::expected<Interval, std::string> read(std::type_identity<Interval>, const State&,
                                              const execution::Occurrence& occurrence) const {
        const auto range = simulation::time::physicalInterval(physical, occurrence.interval);
        if (!range) {
            return std::unexpected("Unable to map the planet interval");
        }
        return Interval{{occurrence.area, occurrence.interval, *range, 0}};
    }

    std::expected<Inventory, std::string> read(std::type_identity<Inventory>, const State&,
                                               const execution::Occurrence&) const {
        return Inventory{base.sample->matter->fields};
    }

    std::expected<Gravity, std::string> read(std::type_identity<Gravity>, const State&,
                                             const execution::Occurrence&) const {
        return Gravity{base.mechanics.field};
    }

    std::expected<void, std::string> apply(const Decision&, State&, const execution::Occurrence&) const {
        return {};
    }

    std::expected<void, std::string> validate(const State&, const State& candidate) const {
        // Check every component, extent, joule and momentum component in S01 order.
        return simulation::gravity::binding::validateProjection(base.mechanics.field, candidate.points);
    }
};
} // namespace derivean::engine::planetRun::binding
