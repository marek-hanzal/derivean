#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "gravity/fn/Gravity.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/ArchivedLayout.hpp"
#include "planet-restoration/fn/ProductionMatter.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/RestoredRunIdentity.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <exception>
#include <format>
#include <type_traits>

namespace derivean::engine::planetRestoration {
namespace {
namespace time = simulation::time;
using ProductionContinuation = decltype(seededPlanet::Store::Sample::continuation);
// A new production continuation requires a codec and compatible graph schema.
static_assert(std::is_same_v<ProductionContinuation, std::monostate>);

std::expected<void, std::string> checkBoundary(const time::SampleTime& clock, std::uint64_t revision) {
    if (!time::validateSampleTime(clock)) {
        return std::unexpected("Invalid S03 clock at planet save boundary");
    }
    // Year zero has revision one. Entering Day Time changes only mode, while each positive interval commits once.
    if (revision == 0 || revision - 1 < clock.step) {
        return std::unexpected("Matter revision precedes the Deep Time boundary stored in the S03 clock");
    }
    const auto deepBoundary = time::deepTimeBoundary(clock.step, clock.stepCount);
    if (!deepBoundary) {
        return std::unexpected("Invalid S03 Deep Time reference boundary");
    }
    if ((revision - 1 == clock.step) != (clock.elapsedSeconds == deepBoundary->elapsedSeconds)) {
        return std::unexpected("Matter revision and S03 elapsed time disagree about committed Day Time intervals");
    }
    return {};
}

} // namespace

std::expected<std::vector<std::byte>, std::string> encode(const planetRun::Status& status) try {
    if (!status.snapshot || status.runIdentity == 0 || status.runIdentity != status.snapshot->runIdentity) {
        return std::unexpected("No committed sample belongs to the selected planet run");
    }
    const auto& snapshot = *status.snapshot;
    const auto& sample = snapshot.sample;
    if (snapshot.version == 0) {
        return std::unexpected("Missing planet initialization version");
    }
    if (!sample || !sample->matter || !sample->matter->fields) {
        return std::unexpected("Selected planet run has no committed matter");
    }
    const auto& [matter, clock, continuation] = *sample;
    const auto& fields = matter->fields;
    const auto& [seed, surfaceRefinements, stepCount, initialTarget, mixingAmplitude] = status.configuration;
    if (const auto valid = planetRun::checkConfiguration(status.configuration); !valid) {
        return std::unexpected(valid.error());
    }
    if (clock.stepCount != stepCount) {
        return std::unexpected("Committed S03 step count differs from the selected planet configuration");
    }
    if (auto valid = checkBoundary(clock, fields->revision); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (snapshot.initialPointCount != planetRun::initialPointCounts[surfaceRefinements]) {
        return std::unexpected("Planet snapshot and run configuration disagree about the initial point count");
    }
    // Validate the sparse ranges and component offsets before production checks obtain S01 spans.
    auto bytes = planetArchive::encodeArchive(
        {{snapshot.runIdentity, seed, snapshot.version, surfaceRefinements, mixingAmplitude},
         fields,
         clock,
         snapshot.layerByPoint,
         {}});
    if (!bytes) {
        return bytes;
    }
    const auto layout = archivedLayout(*fields, snapshot.layerByPoint, snapshot.initialPointCount);
    if (!layout) {
        return std::unexpected(layout.error());
    }
    if (auto valid = checkProductionMatter(*fields, snapshot.layerByPoint, snapshot.initialPointCount, mixingAmplitude);
        !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const auto& liveLayout = matter->layout;
    if (layout->coverage.lowerMeters != liveLayout.coverage.lowerMeters ||
        layout->coverage.upperMeters != liveLayout.coverage.upperMeters ||
        layout->cellWidthMeters != liveLayout.cellWidthMeters ||
        layout->maximumReferences != liveLayout.maximumReferences) {
        return std::unexpected("Live planet index layout does not match the layout recoverable from the archive");
    }
    if (!snapshot.material.belongsTo(fields) || snapshot.material.size() != fields->extents.size() ||
        !snapshot.mechanics.field || snapshot.mechanics.field->fields != fields ||
        snapshot.mechanics.field->massesKilograms.size() != fields->extents.size() ||
        snapshot.mechanics.volumes.size() != fields->extents.size() || snapshot.reference.fields != fields) {
        return std::unexpected("Selected planet run has incomplete or unrelated S04, S05 or surface columns");
    }
    return bytes;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

std::expected<planetRun::Status, std::string> decode(std::span<const std::byte> bytes,
                                                     std::uint64_t firstAvailableIdentity,
                                                     std::size_t workerCount) try {
    auto archive = planetArchive::decodeArchive(bytes);
    if (!archive) {
        return std::unexpected(std::move(archive.error()));
    }
    auto& [metadata, fields, clock, layers, continuation] = *archive;
    if (metadata.initializationVersion == 0) {
        return std::unexpected("Missing planet initialization version");
    }
    if (!continuation.empty()) {
        return std::unexpected("Unsupported continuation for the production planet graph");
    }
    if (firstAvailableIdentity == 0 || metadata.originRunIdentity == 0) {
        return std::unexpected("A restored planet requires a run identity and a saved origin");
    }
    const auto runIdentity = planetRun::restoredRunIdentity(firstAvailableIdentity, metadata.originRunIdentity);
    if (!runIdentity) {
        return std::unexpected(runIdentity.error());
    }
    // Both targets are intent for this new paused session. The saved clock retains the physical step count.
    const planetRun::Configuration configuration{metadata.seed, metadata.surfaceRefinements, clock.stepCount,
                                                 clock.step, metadata.mixingAmplitude};
    if (const auto valid = planetRun::checkConfiguration(configuration); !valid) {
        return std::unexpected(valid.error());
    }
    const auto revision = fields->revision;
    if (auto valid = checkBoundary(clock, revision); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const auto initialPointCount = planetRun::initialPointCounts[configuration.surfaceRefinements];
    auto layout = archivedLayout(*fields, layers, initialPointCount);
    if (!layout) {
        return std::unexpected(std::move(layout.error()));
    }
    if (auto valid = checkProductionMatter(*fields, layers, initialPointCount, metadata.mixingAmplitude); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    auto matter = restoreInventory(*fields, *layout);
    if (!matter) {
        return std::unexpected("Invalid restored S01 inventory. " + matter.error());
    }
    fields.reset();
    // Independent reads retain the same checked S01 view. None replays an interval.
    const auto& source = (*matter)->fields;
    std::expected<std::vector<simulation::thermodynamics::ThermodynamicState>,
                  simulation::hydrostatic::MaterialRecoveryError>
        materialStates;
    std::expected<simulation::gravity::GravityMechanics, std::string> mechanics;
    std::expected<world::SurfaceReference, std::string> reference;
    WorkQueue workers{std::min<std::size_t>(workerCount, 3)};
    workers.runBatch(3, [&](std::size_t task) {
        if (task == 0) {
            materialStates = simulation::hydrostatic::recoverMaterialStates(*source);
        } else if (task == 1) {
            auto field = simulation::gravity::assembleGravityField(source);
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
        } else {
            reference = world::measureSurfaceReference(*matter);
        }
    });
    if (!materialStates) {
        const auto& failure = materialStates.error();
        if (failure.point) {
            const auto domain =
                failure.materialError.failure == simulation::thermodynamics::ThermodynamicFailure::unsupportedState
                    ? " Outside the S04 material domain."
                    : "";
            return std::unexpected(
                std::format("Restored material point {}. {}{}", *failure.point, failure.materialError.reason, domain));
        }
        return std::unexpected(failure.materialError.reason);
    }
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error()));
    }
    const auto count = source->extents.size();
    if (materialStates->size() != count || !mechanics->field || mechanics->field->fields != source ||
        mechanics->volumes.size() != count) {
        return std::unexpected("Incomplete or unrelated S04 or S05 columns at the restored boundary");
    }
    if (!reference) {
        return std::unexpected(std::move(reference.error()));
    }
    auto sample = std::make_shared<const seededPlanet::Store::Sample>(
        seededPlanet::Store::Sample{std::move(*matter), clock, ProductionContinuation{}});
    auto snapshot = std::make_shared<const planetRun::Snapshot>(
        *runIdentity, std::move(sample), std::move(*materialStates), std::move(*mechanics), std::move(layers),
        std::move(*reference), metadata.initializationVersion, initialPointCount);
    return planetRun::Status{*runIdentity,
                             configuration,
                             configuration.targetStep,
                             planetRun::Phase::paused,
                             {},
                             std::move(snapshot),
                             planetRun::Revision{metadata.originRunIdentity, revision, clock}};
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}
} // namespace derivean::engine::planetRestoration
