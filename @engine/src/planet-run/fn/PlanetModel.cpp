#include "planet-run/schema/PlanetModel.hpp"

#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-evolution/fn/AdvancePlanet.hpp"
#include "planet-evolution/fn/InitializePlanetSurface.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <format>
#include <optional>
#include <utility>
#include <vector>

namespace derivean::engine::planetRun {
namespace {

PlanetModel::Result describe(Snapshot state, const Snapshot* previous = nullptr) {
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
        planetInterval::recordCommittedInterval(*previous, *snapshot, std::nullopt);
    }
    return snapshot;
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

    auto initialSurface =
        simulation::planetEvolution::initializePlanetSurface(*initialized->matter->fields, initialized->material);
    if (!initialSurface) {
        return std::unexpected(std::move(initialSurface.error()));
    }
    auto sharedCrustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(
        std::move(initialSurface->crustalSurface));
    auto sharedColumnSkinTemperatures =
        std::make_shared<const std::vector<double>>(std::move(initialSurface->columnSkinTemperaturesKelvin));

    const auto reference = initialized->matter->reference;
    ProductionContinuation initialContinuation{
        .morphologyMemory = nullptr,
        .crustalSurface = sharedCrustalSurface,
    };
    auto sample = std::make_shared<const PlanetSample>(
        PlanetSample{std::move(initialized->matter), *boundary, std::move(initialContinuation)});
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
    if (!simulation::time::validatePreparedSample(base.sample->time, prepared)) {
        return std::unexpected("Invalid planet time transition");
    }
    const auto& prior = base.sample->continuation;
    const simulation::planetEvolution::PlanetStepInputs inputs{
        .physicsStage = base.physicsStage,
        .workQueue = &queue,
        .cancellation = cancellation,
        .priorMorphologyMemory = prior.morphologyMemory.get(),
        .priorCrustalSurface = prior.crustalSurface.get(),
        .priorColumnSkinTemperaturesKelvin = base.columnSurfaceSkinTemperaturesKelvin
                                                 ? std::span<const double>{*base.columnSurfaceSkinTemperaturesKelvin}
                                                 : std::span<const double>{},
        .historyLedger = runHistory ? &runHistory->ledger : nullptr,
        .historyRunIdentifier = base.runIdentity,
        .historyPublishSequence = nextPublishSequence,
    };
    auto step = simulation::planetEvolution::advancePlanet(*base.sample->matter->fields, *base.material.values,
                                                           prepared.physical, inputs);
    if (!step) {
        return std::unexpected(std::format("Planet step at {} s (duration {} s). {}",
                                           prepared.physical.beginSeconds.str(),
                                           prepared.physical.durationSeconds.str(), step.error()));
    }

    auto matter = world::makeMatterView(std::move(step->planet.fields));
    if (!matter) {
        return std::unexpected(std::move(matter.error()));
    }
    auto field = simulation::gravity::assembleGravityField((*matter)->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    auto mechanics = simulation::gravity::gravityMechanicsWithDiagnostics(*field, cancellation, &queue);
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error().reason));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    auto& tectonics = step->planet;
    ProductionContinuation continuation{
        .morphologyMemory = std::make_shared<const simulation::crustalTectonics::PlanetaryMorphologyMemory>(
            std::move(tectonics.morphologyMemory)),
        .crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(
            std::move(tectonics.crustalSurface)),
    };
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{*matter, prepared.after, continuation});
    auto surface =
        std::make_shared<const simulation::crustalTectonics::TectonicSurfaceState>(std::move(tectonics.surfaceState));
    auto temperatures = std::make_shared<const std::vector<double>>(std::move(step->columnSkinTemperaturesKelvin));
    return describe({base.runIdentity, std::move(sample), std::move(step->planet.states), std::move(*mechanics),
                     (*matter)->reference, base.version, base.initialPointCount, std::move(surface),
                     std::move(continuation.crustalSurface), std::move(temperatures), base.planetSeed,
                     base.physicsStage},
                    &base);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRun
