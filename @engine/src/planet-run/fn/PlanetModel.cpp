#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/InitializationQueue.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cmath>

namespace derivean::engine::planetRun {
namespace {
PlanetModel::Result describe(Snapshot state) {
    const auto& matter = state.sample->matter;
    const auto count = matter->fields->extents.size();
    if (state.material.size() != count || state.layerByPoint.size() != count ||
        state.mechanics.volumes.size() != count || !state.mechanics.field ||
        state.mechanics.field->fields != matter->fields) {
        return std::unexpected("Incomplete or unrelated planet columns");
    }
    auto reference = world::measureSurfaceReference(matter);
    if (!reference) {
        return std::unexpected(std::move(reference.error()));
    }
    state.reference = std::move(*reference);
    return std::make_shared<const Snapshot>(std::move(state));
}
} // namespace

PlanetModel::Result PlanetModel::initialize(Configuration configuration, std::uint64_t runIdentity,
                                            std::stop_token cancellation, WorkQueue& queue) {
    if (auto valid = checkConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    // Same four-shell partition and S06 angular force budget as S08 (docs/seeded-graph.md).
    constexpr std::size_t shellCount = 4;
    const auto refinements = configuration.surfaceRefinements;
    const auto maximumRelativeForceResidual = std::ldexp(1. / 3, -static_cast<int>(refinements));
    seededPlanet::Store store;
    InitializationQueue workers{queue, cancellation};
    auto initial =
        seededPlanet::initializePlanet(store, {}, workers, configuration.stepCount, {}, shellCount, refinements, 0,
                                       maximumRelativeForceResidual, {configuration.seed, configuration.mixingAmplitude},
                                       cancellation);
    if (!initial) {
        return std::unexpected(std::move(initial.error().reason));
    }
    if (!initial->sample || initial->sample != store.read()) {
        return std::unexpected("Missing publication of the seeded planet");
    }
    return describe({runIdentity,
                     std::move(initial->sample),
                     std::move(initial->material),
                     std::move(initial->mechanics),
                     std::move(initial->layerByPoint),
                     {},
                     initial->version});
}

PlanetModel::Result PlanetModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                         WorkQueue& queue) {
    if (!base.sample || !base.sample->matter || !base.sample->matter->fields) {
        return std::unexpected("Planet step requires a committed sample");
    }
    if (!base.material.belongsTo(base.sample->matter->fields)) {
        return std::unexpected("S04 material does not belong to this planet inventory");
    }
    // S03 publishes privately until the derived columns have been rebound and verified.
    seededPlanet::Store store{*base.sample};
    const auto root = simulation::interval::rootInterval(base.sample->matter->fields->revision);
    auto attempt = execution::beginSample<binding::PlanetGraph>(
        store, store.read(), prepared, binding::PlanetBindings{base, prepared.physical}, {{1, "planet", 0, root}});
    const auto outcome = execution::executeSample(attempt, queue);
    if (!outcome) {
        return std::unexpected(outcome.error().reason);
    }
    if (*outcome != execution::ExecutionStatus::committed || !attempt.published || attempt.published != store.read()) {
        return std::unexpected("Missing S03 publication for planet step");
    }

    // S04 inputs were verified by validateProjection. Bind S05 to the new fields only after checking
    // all ordered masses and coordinates bit for bit, as at S08 publication.
    auto field = simulation::gravity::assembleGravityField(attempt.published->matter->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    if (auto same = seededPlanet::verifyGravitySources(*base.mechanics.field, **field); !same) {
        return std::unexpected(std::move(same.error()));
    }
    auto next = base;
    next.sample = std::move(attempt.published);
    next.material.source = next.sample->matter->fields;
    next.mechanics.field = std::move(*field);
    return describe(std::move(next));
}
} // namespace derivean::engine::planetRun
