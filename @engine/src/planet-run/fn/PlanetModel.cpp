#include "planet-run/schema/PlanetModel.hpp"

#include "calculation-execution/fn/ExecuteSample.hpp"
#include "gravity/fn/Gravity.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <format>
#include <optional>
#include <utility>

namespace derivean::engine::planetRun {
namespace {

PlanetModel::Result describe(Snapshot state, const Snapshot* previous = nullptr,
                             const execution::ExecutionCounts& counts = {}) {
    const auto& matter = state.sample->matter;
    const std::size_t count = world::cellCount(*matter->fields);
    if (!state.material.belongsTo(matter->fields) || state.material.size() != count ||
        state.mechanics.volumes.size() != count || !state.mechanics.field ||
        state.mechanics.field->fields != matter->fields) {
        return std::unexpected("Incomplete or unrelated planet columns");
    }
    state.reference = matter->reference;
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

PlanetModel::Result publishStep(const Snapshot& base, PlanetSampleStore::View sample, PlanetBindings& bindings,
                                const execution::ExecutionCounts& counts, std::stop_token cancellation,
                                core::WorkQueue& queue) {
    // Build the 3D Barnes-Hut octree and evaluate gravity mechanics exactly once on the finalized published fields.
    auto field = simulation::gravity::assembleGravityField(sample->matter->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    auto mechanics = simulation::gravity::gravityMechanicsWithDiagnostics(*field, cancellation, &queue);
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error().reason));
    }
    const auto reference = sample->matter->reference;
    return describe({base.runIdentity, std::move(sample), *bindings.material, std::move(*mechanics), reference,
                     base.version, base.initialPointCount, bindings.tectonicSurface},
                    &base, counts);
}

} // namespace

PlanetModel::Result PlanetModel::initialize(Configuration configuration, std::uint64_t runIdentity,
                                            std::stop_token cancellation, core::WorkQueue& queue) try {
    if (auto valid = checkConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const auto boundary = simulation::time::deepTimeBoundary(0U, configuration.stepCount);
    if (!boundary) {
        return std::unexpected("Invalid Deep Time boundary");
    }
    const simulation::planetInitialization::PlanetInitializationConfiguration initConfiguration{
        .seed = configuration.seed,
        .subdivisionLevel = configuration.surfaceRefinements,
        .radialLayerCount = defaultRadialLayerCount,
        .massKilograms = configuration.massKilograms,
        .ironMassFraction = configuration.ironMassFraction,
        .silicateMassFraction = 1.0 - configuration.ironMassFraction,
        .potentialTemperatureKelvin = configuration.potentialTemperatureKelvin,
        .mixingAmplitude = configuration.mixingAmplitude,
    };
    auto initialized = simulation::planetInitialization::initializePlanet(initConfiguration, cancellation, &queue);
    if (!initialized) {
        return std::unexpected(std::move(initialized.error()));
    }
    const auto reference = initialized->matter->reference;
    auto sample = std::make_shared<const PlanetSampleStore::Sample>(
        PlanetSampleStore::Sample{std::move(initialized->matter), *boundary, ProductionContinuation{}});
    return describe({runIdentity, std::move(sample), std::move(initialized->material),
                     std::move(initialized->mechanics), reference,
                     simulation::planetInitialization::initializationAlgorithmVersion});
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

PlanetModel::Result PlanetModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                         core::WorkQueue& queue, std::stop_token cancellation) try {
    if (!base.sample || !base.sample->matter || !base.sample->matter->fields) {
        return std::unexpected("Planet step requires committed material fields");
    }
    if (!base.material.belongsTo(base.sample->matter->fields)) {
        return std::unexpected("Planet step requires matching committed thermodynamic states");
    }
    PlanetSampleStore store(*base.sample);
    PlanetBindings bindings{cancellation, prepared.physical, base.material.values, &queue};
    PlanetQueue workers{queue, cancellation};
    const auto root = simulation::interval::rootInterval(base.sample->matter->fields->revision);
    const std::vector<execution::Activation> activations{
        {1U, "planet", 0U, root},
    };
    auto attempt = execution::beginSample<PlanetGraph>(store, store.read(), prepared, std::move(bindings), activations);
    const auto outcome = execution::executeSample(attempt, workers);
    if (!outcome) {
        return std::unexpected(describeFailure(outcome.error(), prepared.physical));
    }
    auto committed = store.read();
    if (!committed || committed->matter->fields->revision != base.sample->matter->fields->revision + 1U) {
        return std::unexpected("Planet step did not publish a new revision");
    }
    return publishStep(base, std::move(committed), attempt.bindings, attempt.counts, cancellation, queue);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRun
