#include "planet-run/schema/PlanetModel.hpp"

#include "calculation-execution/fn/ExecuteSample.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "gravity/fn/Gravity.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <format>
#include <optional>
#include <utility>
#include <vector>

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

    // Compute authoritative outer radiating surface skin temperatures from finalized post-second-half-thermal states
    // and combine with active cooling lava flows on L_surface (preserving unchanged initial skin temperatures on
    // Stage 0 StaticHydrostatic).
    const bool thermalActive = simulation::planetInitialization::isThermalEvolutionEnabled(base.physicsStage);
    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = simulation::thermalEvolution::makeDefaultThermalStepConfiguration();
    std::vector<double> columnSkinTemperatures;
    if (!thermalActive && base.columnSurfaceSkinTemperaturesKelvin &&
        base.columnSurfaceSkinTemperaturesKelvin->size() == sample->matter->grid->totalCellCount) {
        columnSkinTemperatures = *base.columnSurfaceSkinTemperaturesKelvin;
    } else {
        columnSkinTemperatures = simulation::thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            *sample->matter->fields, *bindings.material, componentLaws, sample->time.elapsedSeconds,
            thermalConfiguration);
    }

    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> finalizedCrustalSurface =
        std::move(bindings.crustalSurface);
    PlanetSampleStore::View finalizedSample = std::move(sample);
    if (finalizedCrustalSurface && thermalActive) {
        const auto speciesLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(componentLaws);
        auto updatedContinuation = finalizedSample->continuation;
        // Release the temporary sample's alias so sole-owned post-tectonics CrustalSurfaceState (~10 MB)
        // can be refreshed in-place with zero deep copy (PlanetGraph allocates a non-const pointee).
        const auto sampleMatter = finalizedSample->matter;
        const auto sampleTime = finalizedSample->time;
        updatedContinuation.crustalSurface.reset();
        finalizedSample.reset();

        const bool distinctFromBase =
            finalizedCrustalSurface.get() != base.crustalSurface.get() &&
            (!base.sample || finalizedCrustalSurface.get() != base.sample->continuation.crustalSurface.get());
        if (distinctFromBase && finalizedCrustalSurface.use_count() == 1) {
            auto mutableSurface =
                std::const_pointer_cast<simulation::crustalSurface::CrustalSurfaceState>(finalizedCrustalSurface);
            columnSkinTemperatures = simulation::crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(
                columnSkinTemperatures, *mutableSurface, &speciesLookup);
            finalizedCrustalSurface = std::move(mutableSurface);
        } else {
            auto copiedSurface = *finalizedCrustalSurface;
            columnSkinTemperatures = simulation::crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(
                columnSkinTemperatures, copiedSurface, &speciesLookup);
            finalizedCrustalSurface =
                std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(std::move(copiedSurface));
        }
        updatedContinuation.crustalSurface = finalizedCrustalSurface;
        finalizedSample = std::make_shared<const PlanetSampleStore::Sample>(
            PlanetSampleStore::Sample{sampleMatter, sampleTime, std::move(updatedContinuation)});
    }
    auto sharedColumnSkinTemperatures = std::make_shared<const std::vector<double>>(std::move(columnSkinTemperatures));

    const auto reference = finalizedSample->matter->reference;
    return describe({base.runIdentity, std::move(finalizedSample), *bindings.material, std::move(*mechanics), reference,
                     base.version, base.initialPointCount, bindings.tectonicSurface, std::move(finalizedCrustalSurface),
                     std::move(sharedColumnSkinTemperatures), base.planetSeed, base.physicsStage},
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
        .silicateMassFraction =
            1.0 - configuration.ironMassFraction - simulation::planetInitialization::defaultPlanetarySulfurMassFraction,
        .sulfurMassFraction = simulation::planetInitialization::defaultPlanetarySulfurMassFraction,
        .potentialTemperatureKelvin = configuration.potentialTemperatureKelvin,
        .mixingAmplitude = configuration.mixingAmplitude,
    };
    auto initialized = simulation::planetInitialization::initializePlanet(initConfiguration, cancellation, &queue);
    if (!initialized) {
        return std::unexpected(std::move(initialized.error()));
    }

    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = simulation::thermalEvolution::makeDefaultThermalStepConfiguration();
    auto columnSkinTemperatures = simulation::thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        *initialized->matter->fields, initialized->material, componentLaws, boundary->elapsedSeconds,
        thermalConfiguration);
    auto initialCrustalSurface = simulation::crustalSurface::initializeCrustalSurface(
        *initialized->matter->fields, initialized->material, componentLaws, columnSkinTemperatures);
    if (!initialCrustalSurface) {
        return std::unexpected(std::move(initialCrustalSurface.error()));
    }
    auto sharedCrustalSurface =
        std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(std::move(*initialCrustalSurface));
    auto sharedColumnSkinTemperatures = std::make_shared<const std::vector<double>>(std::move(columnSkinTemperatures));

    const auto reference = initialized->matter->reference;
    ProductionContinuation initialContinuation{
        .morphologyMemory = nullptr,
        .crustalSurface = sharedCrustalSurface,
    };
    auto sample = std::make_shared<const PlanetSampleStore::Sample>(
        PlanetSampleStore::Sample{std::move(initialized->matter), *boundary, std::move(initialContinuation)});
    return describe({runIdentity, std::move(sample), std::move(initialized->material),
                     std::move(initialized->mechanics), reference,
                     simulation::planetInitialization::initializationAlgorithmVersion, std::nullopt, nullptr,
                     std::move(sharedCrustalSurface), std::move(sharedColumnSkinTemperatures), configuration.seed,
                     configuration.physicsStage});
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

PlanetModel::Result PlanetModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                         core::WorkQueue& queue, std::stop_token cancellation,
                                         PlanetRunHistory* runHistory, std::uint64_t nextPublishSequence) try {
    if (!base.sample || !base.sample->matter || !base.sample->matter->fields) {
        return std::unexpected("Planet step requires committed material fields");
    }
    if (!base.material.belongsTo(base.sample->matter->fields)) {
        return std::unexpected("Planet step requires matching committed thermodynamic states");
    }
    PlanetSampleStore::View committed;
    PlanetBindings finalBindings{};
    execution::ExecutionCounts counts{};
    {
        PlanetSampleStore store(*base.sample);
        PlanetBindings bindings{cancellation,
                                prepared.physical,
                                base.material.values,
                                &queue,
                                runHistory != nullptr ? &runHistory->ledger : nullptr,
                                base.runIdentity,
                                nextPublishSequence,
                                base.physicsStage};
        PlanetQueue workers{queue, cancellation};
        const auto root = simulation::interval::rootInterval(base.sample->matter->fields->revision);
        const std::vector<execution::Activation> activations{
            {1U, "planet", 0U, root},
        };
        auto attempt =
            execution::beginSample<PlanetGraph>(store, store.read(), prepared, std::move(bindings), activations);
        const auto outcome = execution::executeSample(attempt, workers);
        if (!outcome) {
            return std::unexpected(describeFailure(outcome.error(), prepared.physical));
        }
        committed = store.read();
        finalBindings = std::move(attempt.bindings);
        counts = attempt.counts;
    }
    if (!committed || committed->matter->fields->revision != base.sample->matter->fields->revision + 1U) {
        return std::unexpected("Planet step did not publish a new revision");
    }
    return publishStep(base, std::move(committed), finalBindings, counts, cancellation, queue);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRun
