#include "planet-run/schema/PlanetModel.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include "planet-run/fn/GravitationalRemapAllowance.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::engine::planetRun {
namespace {
PlanetModel::Result describe(Snapshot state, const Snapshot* previous = nullptr,
                             const execution::ExecutionCounts& counts = {},
                             std::optional<double> remapAllowanceJoules = std::nullopt) {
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
        planetInterval::recordCommittedInterval(*previous, *snapshot, counts, remapAllowanceJoules);
    }
    return snapshot;
}

PlanetModel::Result describeRefinement(const Snapshot& base, seededPlanet::Store::View sample,
                                       simulation::gravity::GravityView field, const PlanetBindings& derived,
                                       const execution::ExecutionCounts& counts) {
    if (!derived.material || !derived.gravity) {
        return std::unexpected("Missing required S04 or S05 result for the refined inventory");
    }
    auto layers = refinedPlanetLayers(base.sample->matter, base.layerByPoint, sample->matter);
    if (!layers) {
        return std::unexpected(std::move(layers.error()));
    }
    if (auto same = seededPlanet::verifyGravitySources(*derived.gravity->field, *field); !same) {
        return std::unexpected(std::move(same.error()));
    }
    auto mechanics = *derived.gravity;
    mechanics.field = std::move(field);
    return describe({base.runIdentity,
                     std::move(sample),
                     *derived.material,
                     std::move(mechanics),
                     std::move(*layers),
                     {},
                     base.version,
                     base.initialPointCount},
                    &base, counts, gravitationalRemapAllowanceJoules(base.mechanics.potentialEnergyJoules));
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
    if (initial->sample->matter->fields->extents.size() != initialPointCounts[refinements]) {
        return std::unexpected("S08 published an unexpected initial planet count");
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
                                         WorkQueue& queue, std::stop_token cancellation) {
    if (!base.sample || !base.sample->matter || !base.sample->matter->fields) {
        return std::unexpected("Planet step requires a committed sample");
    }
    const auto& original = *base.sample->matter->fields;
    if (!base.material.belongsTo(base.sample->matter->fields) || base.material.size() != original.extents.size() ||
        base.layerByPoint.size() != original.extents.size() || !base.mechanics.field ||
        base.mechanics.field->fields != base.sample->matter->fields ||
        base.mechanics.volumes.size() != original.extents.size()) {
        return std::unexpected("S04, S05 or layer columns do not belong to this planet inventory");
    }
    if (world::hasMaterialFieldGradients(original)) {
        return std::unexpected("Planet steps require homogeneous material and gravity sources");
    }

    const auto pointCount = original.extents.size();
    constexpr auto maximumPointCount = std::numeric_limits<std::uint32_t>::max();
    if (base.initialPointCount == 0 || base.initialPointCount > maximumPointCount - maximumAddedCompositionPoints ||
        pointCount < base.initialPointCount || pointCount - base.initialPointCount > maximumAddedCompositionPoints) {
        return std::unexpected("Planet point count is outside its initial refinement budget");
    }
    const auto pointLimit = base.initialPointCount + maximumAddedCompositionPoints;
    // Two owner searches can each examine the original inventory. The remap and publication can each
    // rebuild or copy the configured maximum index.
    const std::uint64_t pointWork = 3 * static_cast<std::uint64_t>(pointLimit) + 16;
    const auto maximumReferences = base.sample->matter->layout.maximumReferences;
    if (maximumReferences > (std::numeric_limits<std::uint64_t>::max() - pointWork) / 2) {
        return std::unexpected("Planet index work budget overflows");
    }

    // S03 holds its candidate in a private store while S04 and S05 are checked for public binding.
    seededPlanet::Store store{*base.sample};
    const auto root = simulation::interval::rootInterval(original.revision);
    refinement::RefinementLimits limits;
    limits.matter.maximumResultPoints = pointLimit;
    limits.maximumSpatialRepairs = 1;
    limits.maximumRequestsPerInterval = compositionInterfaceOwners;
    limits.budget.work = pointWork + 2 * static_cast<std::uint64_t>(maximumReferences);
    auto derivation = planetDerivation(base, cancellation);
    auto inputs = planetRefinementInputs(derivation, pointLimit);
    auto attempt = refinement::beginRefinementSample<PlanetGraph, PlanetBindings>(
        store, store.read(), prepared, root, std::move(inputs), limits, {}, std::move(derivation));
    PlanetQueue workers{queue, cancellation};
    const auto outcome = execution::executeSample(attempt, workers);
    if (!outcome) {
        return std::unexpected(outcome.error().reason);
    }
    if (*outcome != execution::ExecutionStatus::committed || !attempt.published || attempt.published != store.read()) {
        return std::unexpected("Missing S03 publication for planet step");
    }

    auto sample = std::move(attempt.published);
    const auto& candidate = *sample->matter->fields;
    auto field = simulation::gravity::assembleGravityField(sample->matter->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    if (attempt.counts.refinedParents != 0) {
        if (attempt.counts.refinedParents != compositionInterfaceOwners || candidate.extents.size() > pointLimit ||
            candidate.extents.size() < pointCount ||
            candidate.extents.size() - pointCount < compositionInterfaceOwners) {
            return std::unexpected("Planet refinement must partition both sides of one composition interface");
        }
        return describeRefinement(base, std::move(sample), std::move(*field), attempt.bindings, attempt.counts);
    }

    // The S09e no-flux projection copies its validated fields verbatim. Check the S04 inputs and S05 source
    // order before sharing the previous derived state with the new revision.
    if (candidate.componentOffsets != original.componentOffsets || candidate.components != original.components ||
        candidate.internalEnergyJoules != original.internalEnergyJoules ||
        candidate.momentumKilogramMetersPerSecond != original.momentumKilogramMetersPerSecond ||
        world::hasMaterialFieldGradients(candidate)) {
        return std::unexpected("Retained sample changed its S04 material inputs");
    }
    if (auto same = seededPlanet::verifyGravitySources(*base.mechanics.field, **field); !same) {
        return std::unexpected(std::move(same.error()));
    }
    Snapshot next{base, std::move(sample)};
    next.material.source = next.sample->matter->fields;
    next.mechanics.field = std::move(*field);
    return describe(std::move(next), &base, attempt.counts);
}
} // namespace derivean::engine::planetRun
