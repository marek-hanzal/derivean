#include "planet-run/schema/PlanetModel.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cmath>
#include <format>
#include <optional>

namespace derivean::engine::planetRun {
namespace {
PlanetModel::Result describe(Snapshot state, const Snapshot* previous = nullptr,
                             const execution::ExecutionCounts& counts = {},
                             std::optional<double> remapAllowanceJoules = std::nullopt,
                             const world::MaterialFields* motionStart = nullptr) {
    const auto& matter = state.sample->matter;
    const auto count = matter->fields->extents.size();
    if (!state.material.belongsTo(matter->fields) || state.material.size() != count ||
        state.layerByPoint.size() != count || state.mechanics.volumes.size() != count || !state.mechanics.field ||
        state.mechanics.field->fields != matter->fields || !state.hasBoundMotion() ||
        state.motion->acceleration.size() != count) {
        return std::unexpected("Incomplete or unrelated planet columns");
    }
    auto reference = world::measureSurfaceReference(matter);
    if (!reference) {
        return std::unexpected(std::move(reference.error()));
    }
    state.reference = std::move(*reference);
    auto snapshot = std::make_shared<Snapshot>(std::move(state));
    if (previous) {
        planetInterval::recordCommittedInterval(*previous, *snapshot, counts, remapAllowanceJoules, motionStart);
    }
    return snapshot;
}

std::string describeFailure(const execution::ExecutionFailure& failure,
                            const simulation::time::PhysicalInterval& root) {
    const auto& occurrence = failure.occurrence;
    const auto range = simulation::time::physicalInterval(root, occurrence.interval).value_or(root);
    const auto& nodes = PlanetGraph::plan.nodes;
    const auto name = occurrence.node < nodes.size() ? nodes[occurrence.node].name : "sample";
    const auto offset = range.beginSeconds - root.beginSeconds;
    return std::format("{} at {} s, duration {} s, area {} (root {} s + {} s). {}", name,
                       motion::motionDuration(range.beginSeconds), motion::motionDuration(range.durationSeconds),
                       occurrence.area, root.beginSeconds.str(), offset.str(), failure.reason);
}

PlanetModel::Result publishMotion(const Snapshot& base, seededPlanet::Store::View sample, PlanetBindings& bindings,
                                  const execution::ExecutionCounts& counts) {
    // S03 copies the final private fields verbatim and advances only their revision. Bind the exact
    // published sources without recomputing the accepted forces or evolving the last interval twice.
    const auto& result = *bindings.stage;
    auto field = simulation::gravity::assembleGravityField(sample->matter->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    if (auto same = seededPlanet::verifyGravitySources(*result.gravity.mechanics.field, **field); !same) {
        return std::unexpected(std::move(same.error()));
    }
    auto mechanics = result.gravity.mechanics;
    mechanics.field = std::move(*field);
    return describe({base.runIdentity,
                     std::move(sample),
                     result.material.states,
                     std::move(mechanics),
                     std::move(bindings.layerByPoint),
                     {},
                     base.version,
                     base.initialPointCount,
                     std::make_shared<const motion::MotionReport>(std::move(bindings.history.report))},
                    &base, counts, bindings.remapAllowanceJoules, bindings.motionStart());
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

    // S08 has joined its final batch. S05 can borrow the same queue for the initial forces.
    const auto gravityBatch = [&workers](std::size_t count, const auto& evaluate) {
        workers.runBatch(count, evaluate);
    };
    auto instant = motion::evaluateStage(matter, motion::recoverMotionMaterial, cancellation, gravityBatch);
    if (!instant) {
        const auto& error = instant.error();
        const auto location = error.point ? std::format("point {}", *error.point) : "whole body";
        return std::unexpected(std::format("Motion at 0 s, {}. {}", location, error.reason));
    }
    if (instant->matter != matter) {
        return std::unexpected("Motion evaluation changed the initial S08 boundary");
    }
    auto report = std::make_shared<motion::MotionReport>();
    report->acceleration = std::move(instant->forces.averages);
    return describe({runIdentity,
                     std::move(initial->sample),
                     std::move(instant->material.states),
                     std::move(instant->gravity.mechanics),
                     std::move(initial->layerByPoint),
                     {},
                     initial->version,
                     std::nullopt,
                     std::move(report)});
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

PlanetModel::Result PlanetModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                         WorkQueue& queue, std::stop_token cancellation) try {
    if (!base.sample || !base.sample->matter || !base.sample->matter->fields) {
        return std::unexpected("Planet step requires a committed sample");
    }
    if (base.motion && !base.hasBoundMotion()) {
        return std::unexpected("Unrelated motion at the previous boundary");
    }
    const auto& fields = base.sample->matter->fields;
    if (!base.material.belongsTo(fields) || base.material.size() != fields->extents.size() || !base.initialPointCount ||
        base.initialPointCount > fields->extents.size()) {
        return std::unexpected("S04 material column or initial point count does not match the planet");
    }

    // Only the private lease sees accepted children before the whole interval and its balances pass.
    seededPlanet::Store store{*base.sample};
    const auto root = simulation::interval::rootInterval(fields->revision);
    const auto limits = planetRefinementLimits(base.initialPointCount);
    auto derivation = planetDerivation(base, cancellation);
    auto inputs = planetRefinementInputs(derivation, limits.matter.maximumResultPoints);
    execution::ExecutionLimits executionLimits;
    executionLimits.maximumSubdivisions = derivation.motionLimits.maximumSubsteps - 1;
    auto attempt = refinement::beginRefinementSample<PlanetGraph, PlanetBindings>(
        store, store.read(), prepared, root, std::move(inputs), limits, executionLimits, std::move(derivation));
    static_assert(decltype(attempt)::preservesSpatialFields);
    PlanetQueue workers{queue, cancellation};
    const auto outcome = execution::executeSample(attempt, workers);
    if (!outcome) {
        auto reason = describeFailure(outcome.error(), prepared.physical);
        if (const auto* earlier = attempt.bindings.unresolvedMaterialTrial()) {
            reason += ". Earlier unresolved S04 trial. " + describeFailure(*earlier, prepared.physical);
        }
        return std::unexpected(std::move(reason));
    }
    if (*outcome != execution::ExecutionStatus::committed || !attempt.published || attempt.published != store.read() ||
        !attempt.bindings.stage) {
        return std::unexpected("Missing S03 publication for planet step");
    }
    return publishMotion(base, std::move(attempt.published), attempt.bindings, attempt.counts);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}
} // namespace derivean::engine::planetRun
