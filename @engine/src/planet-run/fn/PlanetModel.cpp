#include "planet-run/schema/PlanetModel.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "seeded-planet/fn/VerifyGravity.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cmath>
#include <format>
#include <optional>

namespace derivean::engine::planetRun {
namespace {
PlanetModel::Result describe(Snapshot state, const Snapshot* previous = nullptr,
                             const execution::ExecutionCounts& counts = {}) {
    const auto& matter = state.sample->matter;
    const auto count = matter->fields->extents.size();
    if (!state.material.belongsTo(matter->fields) || state.material.size() != count ||
        state.layerByPoint.size() != count || state.mechanics.volumes.size() != count || !state.mechanics.field ||
        state.mechanics.field->fields != matter->fields) {
        return std::unexpected("Incomplete or unrelated planet columns");
    }
    auto reference = world::measureSurfaceReference(matter);
    if (!reference) {
        return std::unexpected(std::move(reference.error()));
    }
    state.reference = std::move(*reference);
    auto snapshot = std::make_shared<Snapshot>(std::move(state));
    if (previous) {
        planetInterval::recordCommittedInterval(*previous, *snapshot, counts, std::nullopt);
    }
    return snapshot;
}

std::string describeFailure(const execution::ExecutionFailure& failure,
                            const simulation::time::PhysicalInterval& root) {
    const auto& occurrence = failure.occurrence;
    const auto& nodes = PlanetGraph::plan.nodes;
    const auto name = occurrence.node < nodes.size() ? nodes[occurrence.node].name : "sample";
    return std::format("{} at {} s (duration {} s). {}", name, root.beginSeconds.str(), root.durationSeconds.str(),
                       failure.reason);
}

PlanetModel::Result publishStep(const Snapshot& base, seededPlanet::Store::View sample, PlanetBindings& bindings,
                                const execution::ExecutionCounts& counts) {
    auto field = simulation::gravity::assembleGravityField(sample->matter->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    if (auto same = seededPlanet::verifyGravitySources(*bindings.mechanics->field, **field); !same) {
        return std::unexpected(std::move(same.error()));
    }
    auto mechanics = *bindings.mechanics;
    mechanics.field = std::move(*field);
    return describe({base.runIdentity,
                     std::move(sample),
                     *bindings.material,
                     std::move(mechanics),
                     base.layerByPoint,
                     {},
                     base.version,
                     base.initialPointCount},
                    &base, counts);
}
} // namespace

PlanetModel::Result PlanetModel::initialize(Configuration configuration, std::uint64_t runIdentity,
                                            std::stop_token cancellation, WorkQueue& queue) try {
    if (auto valid = checkConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    // Same four-shell partition and S06 angular force budget as S08 (docs/seeded-graph.md).
    constexpr std::size_t shellCount = 4;
    const auto refinements = configuration.surfaceRefinements;
    const auto maximumRelativeForceResidual = std::ldexp(1. / 3, -static_cast<int>(refinements));
    seededPlanet::Store store;
    PlanetQueue workers{queue, cancellation};
    auto initial = seededPlanet::initializePlanet(store, {}, workers, configuration.stepCount, {}, shellCount,
                                                  refinements, 0, maximumRelativeForceResidual,
                                                  {configuration.seed, configuration.mixingAmplitude}, cancellation);
    if (!initial) {
        return std::unexpected(std::move(initial.error().reason));
    }
    if (!initial->sample || initial->sample != store.read()) {
        return std::unexpected("Missing publication of the seeded planet");
    }
    const auto& matter = initial->sample->matter;
    if (matter->fields->extents.size() != initialPointCounts[refinements]) {
        return std::unexpected("S08 published an unexpected initial planet count");
    }
    return describe({runIdentity,
                     std::move(initial->sample),
                     std::move(initial->material),
                     std::move(initial->mechanics),
                     std::move(initial->layerByPoint),
                     {},
                     initial->version});
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

PlanetModel::Result PlanetModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                         WorkQueue& queue, std::stop_token cancellation) try {
    if (!base.sample || !base.sample->matter || !base.sample->matter->fields) {
        return std::unexpected("Planet step requires a committed sample");
    }
    const auto& fields = base.sample->matter->fields;
    const auto count = fields->extents.size();
    if (!base.material.belongsTo(fields) || base.material.size() != count || !base.mechanics.field ||
        base.mechanics.field->fields != fields || base.mechanics.volumes.size() != count ||
        base.layerByPoint.size() != count || !base.initialPointCount || base.initialPointCount > count) {
        return std::unexpected("S04 material, S05 gravity or initial point count does not match the planet");
    }

    seededPlanet::Store store{*base.sample};
    const auto root = simulation::interval::rootInterval(fields->revision);
    std::vector<execution::Activation> activations{{1, "", 0, root}};
    auto attempt = execution::beginSample<PlanetGraph>(store, store.read(), prepared, PlanetBindings{cancellation},
                                                       std::move(activations));
    static_assert(decltype(attempt)::preservesSpatialFields);
    PlanetQueue workers{queue, cancellation};
    const auto outcome = execution::executeSample(attempt, workers);
    if (!outcome) {
        return std::unexpected(describeFailure(outcome.error(), prepared.physical));
    }
    if (*outcome != execution::ExecutionStatus::committed || !attempt.published || attempt.published != store.read() ||
        !attempt.bindings.material || !attempt.bindings.mechanics) {
        return std::unexpected("Missing S03 publication for planet step");
    }
    return publishStep(base, std::move(attempt.published), attempt.bindings, attempt.counts);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}
} // namespace derivean::engine::planetRun
