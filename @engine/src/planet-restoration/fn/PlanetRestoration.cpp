#include "planet-restoration/fn/PlanetRestoration.hpp"

#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/ArchiveMorphologyMemory.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/RestoredRunIdentity.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <format>
#include <utility>

namespace derivean::engine::planetRestoration {

std::expected<std::vector<std::byte>, std::string> encode(const planetRun::Status& status) {
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter ||
        !status.snapshot->sample->matter->fields) {
        return std::unexpected("No committed planet to archive");
    }
    const auto& snapshot = *status.snapshot;
    const planetArchive::Metadata metadata{
        .originRunIdentity = snapshot.runIdentity,
        .seed = status.configuration.seed,
        .initializationVersion = snapshot.version,
        .surfaceRefinements = status.configuration.surfaceRefinements,
        .mixingAmplitude = status.configuration.mixingAmplitude,
        .massKilograms = status.configuration.massKilograms,
        .ironMassFraction = status.configuration.ironMassFraction,
        .potentialTemperatureKelvin = status.configuration.potentialTemperatureKelvin,
    };
    std::vector<std::byte> continuationBytes;
    if (snapshot.sample->continuation.morphologyMemory) {
        auto encodedMorphology = planetArchive::encodeMorphologyMemory(*snapshot.sample->continuation.morphologyMemory);
        if (!encodedMorphology) {
            return std::unexpected(std::move(encodedMorphology.error()));
        }
        continuationBytes = std::move(*encodedMorphology);
    }
    return planetArchive::encodeArchive(
        {metadata, snapshot.sample->matter->fields, snapshot.sample->time, std::move(continuationBytes)},
        planetArchive::productionGraphSchema);
}

std::expected<planetRun::Status, std::string> decode(std::span<const std::byte> bytes,
                                                     std::uint64_t firstAvailableIdentity,
                                                     std::size_t workerCount) try {
    auto decoded = planetArchive::decodeArchive(bytes, planetArchive::productionGraphSchema);
    if (!decoded) {
        return std::unexpected(std::move(decoded.error()));
    }
    const auto& metadata = decoded->metadata;
    const auto& clock = decoded->time;
    const auto runIdentity = planetRun::restoredRunIdentity(firstAvailableIdentity, metadata.originRunIdentity);
    if (!runIdentity) {
        return std::unexpected(runIdentity.error());
    }
    const planetRun::Configuration configuration{
        .seed = metadata.seed,
        .surfaceRefinements = metadata.surfaceRefinements,
        .stepCount = clock.stepCount,
        .targetStep = clock.step,
        .mixingAmplitude = metadata.mixingAmplitude,
        .massKilograms = metadata.massKilograms,
        .ironMassFraction = metadata.ironMassFraction,
        .potentialTemperatureKelvin = metadata.potentialTemperatureKelvin,
    };
    if (auto valid = planetRun::checkConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }

    auto matter = world::makeMatterView(*decoded->matter);
    if (!matter) {
        return std::unexpected("Invalid restored Voronoi matter: " + matter.error());
    }
    const auto& fields = (*matter)->fields;
    const std::uint64_t revision = fields->revision;

    std::expected<std::vector<simulation::thermodynamics::ThermodynamicState>,
                  simulation::thermodynamics::MaterialRecoveryError>
        materialStates;
    std::expected<simulation::gravity::GravityMechanics, std::string> mechanics;
    core::WorkQueue workers{std::min<std::size_t>(std::max<std::size_t>(workerCount, 1U), 2U)};
    workers.runBatch(2U, [&](std::size_t task) {
        if (task == 0U) {
            materialStates = simulation::thermodynamics::recoverMaterialStates(*fields);
        } else {
            auto field = simulation::gravity::assembleGravityField(fields);
            if (!field) {
                mechanics = std::unexpected(std::move(field.error()));
                return;
            }
            auto integrated = simulation::gravity::gravityMechanicsWithDiagnostics(*field);
            if (!integrated) {
                mechanics = std::unexpected(std::move(integrated.error().reason));
                return;
            }
            mechanics = std::move(*integrated);
        }
    });
    if (!materialStates) {
        return std::unexpected("Restored material recovery failed: " + materialStates.error().materialError.reason);
    }
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error()));
    }

    planetRun::ProductionContinuation restoredContinuation{};
    if (!decoded->continuation.empty()) {
        auto decodedMorphology =
            planetArchive::decodeMorphologyMemory(decoded->continuation, fields->grid->totalCellCount,
                                                  static_cast<std::uint32_t>(fields->grid->edges.size()));
        if (!decodedMorphology) {
            return std::unexpected("Restored morphology continuation failed: " + decodedMorphology.error());
        }
        restoredContinuation.morphologyMemory =
            std::make_shared<const simulation::crustalTectonics::PlanetaryMorphologyMemory>(
                std::move(*decodedMorphology));
    }

    const auto reference = (*matter)->reference;
    auto sample = std::make_shared<const planetRun::PlanetSampleStore::Sample>(
        planetRun::PlanetSampleStore::Sample{std::move(*matter), clock, std::move(restoredContinuation)});
    auto snapshot =
        std::make_shared<const planetRun::Snapshot>(*runIdentity, std::move(sample), std::move(*materialStates),
                                                    std::move(*mechanics), reference, metadata.initializationVersion);
    return planetRun::Status{
        *runIdentity,
        configuration,
        configuration.targetStep,
        planetRun::Phase::paused,
        {},
        std::move(snapshot),
        planetRun::Revision{metadata.originRunIdentity, revision, clock},
    };
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRestoration
