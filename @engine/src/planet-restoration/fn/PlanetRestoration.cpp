#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/ArchivedLayout.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/RestoredRunIdentity.hpp"
#include "seeded-planet/fn/RecoverMaterial.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cmath>
#include <exception>
#include <format>
#include <limits>
#include <type_traits>

namespace derivean::engine::planetRestoration {
namespace {
namespace time = simulation::time;
using ProductionContinuation = decltype(seededPlanet::Store::Sample::continuation);
// A new production continuation requires a codec and compatible graph schema.
static_assert(std::is_same_v<ProductionContinuation, std::monostate>);

std::expected<void, std::string> checkProductionMatter(const world::MaterialFields& fields, double mixingAmplitude) {
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("The production planet graph cannot continue from spatial material gradients");
    }
    for (std::size_t point = 0; point < fields.momentumKilogramMetersPerSecond.size(); ++point) {
        const auto momentum = fields.momentumKilogramMetersPerSecond[point];
        if (momentum != world::Vector3Double{}) {
            return std::unexpected(std::format("Production planet point {} must be at rest, got ({}, {}, {}) kg m/s",
                                               point, momentum.coordinateX, momentum.coordinateY,
                                               momentum.coordinateZ));
        }
    }
    if (mixingAmplitude != 0) {
        return {};
    }

    namespace material = simulation::thermodynamics;
    constexpr simulation::initialPlanet::Parameters initial;
    // The common shell and tetrahedron weights cancel in a fraction. Allow rounding in the two
    // mass products, their sum, the division and the final difference from the scenario input.
    constexpr double absoluteRoundoff = 8 * std::numeric_limits<double>::epsilon();
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto components = world::pointComponents(fields, point);
        const double kilograms = world::componentMassKilograms(components);
        if (components.size() != 2 || components[0].component != material::ironComponent ||
            components[1].component != material::forsteriteComponent ||
            !(std::abs(components[0].kilograms / kilograms - initial.ironMassFraction) <= absoluteRoundoff &&
              std::abs(components[1].kilograms / kilograms - initial.silicateMassFraction) <= absoluteRoundoff)) {
            return std::unexpected(
                std::format("Zero mixing amplitude requires the S07 composition at point {}", point));
        }
    }
    return {};
}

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
    const auto& [runIdentity, sample, material, mechanics, layers, reference, version, initialPointCount] =
        *status.snapshot;
    if (version == 0) {
        return std::unexpected("Missing planet initialization version");
    }
    if (!sample || !sample->matter || !sample->matter->fields) {
        return std::unexpected("Selected planet run has no committed matter");
    }
    const auto& [matter, clock, continuation] = *sample;
    const auto& fields = matter->fields;
    const auto& [seed, surfaceRefinements, stepCount, initialTarget, mixingAmplitude] = status.configuration;
    if (auto valid = checkProductionMatter(*fields, mixingAmplitude); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (const auto valid = planetRun::checkConfiguration(status.configuration); !valid) {
        return std::unexpected(valid.error());
    }
    if (clock.stepCount != stepCount) {
        return std::unexpected("Committed S03 step count differs from the selected planet configuration");
    }
    if (auto valid = checkBoundary(clock, fields->revision); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (initialPointCount != planetRun::initialPointCounts[surfaceRefinements]) {
        return std::unexpected("Planet snapshot and run configuration disagree about the initial point count");
    }
    const auto layout = archivedLayout(*fields, layers, initialPointCount, clock.step != 0 && mixingAmplitude != 0);
    if (!layout) {
        return std::unexpected(layout.error());
    }
    const auto& liveLayout = matter->layout;
    if (layout->coverage.lowerMeters != liveLayout.coverage.lowerMeters ||
        layout->coverage.upperMeters != liveLayout.coverage.upperMeters ||
        layout->cellWidthMeters != liveLayout.cellWidthMeters ||
        layout->maximumReferences != liveLayout.maximumReferences) {
        return std::unexpected("Live planet index layout does not match the layout recoverable from the archive");
    }
    if (!material.belongsTo(fields) || material.size() != fields->extents.size() || !mechanics.field ||
        mechanics.field->fields != fields || mechanics.volumes.size() != fields->extents.size() ||
        reference.fields != fields) {
        return std::unexpected("Selected planet run has incomplete or unrelated S04, S05 or surface columns");
    }
    return planetArchive::encodeArchive(
        {{runIdentity, seed, version, surfaceRefinements, mixingAmplitude}, fields, clock, layers, {}});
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
    if (auto valid = checkProductionMatter(*fields, metadata.mixingAmplitude); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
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
    auto layout = archivedLayout(*fields, layers, initialPointCount, clock.step != 0 && metadata.mixingAmplitude != 0);
    if (!layout) {
        return std::unexpected(std::move(layout.error()));
    }
    auto matter = restoreInventory(*fields, *layout);
    if (!matter) {
        return std::unexpected("Invalid restored S01 inventory. " + matter.error());
    }
    fields.reset();
    WorkQueue workers{workerCount};
    auto material = seededPlanet::recoverMaterial(*(*matter)->fields, layers, workers);
    if (!material) {
        return std::unexpected(std::move(material.error()));
    }
    auto field = simulation::gravity::assembleGravityField((*matter)->fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    auto mechanics = simulation::gravity::gravityMechanics(*field);
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error()));
    }
    auto reference = world::measureSurfaceReference(*matter);
    if (!reference) {
        return std::unexpected(std::move(reference.error()));
    }
    auto sample = std::make_shared<const seededPlanet::Store::Sample>(
        seededPlanet::Store::Sample{std::move(*matter), clock, ProductionContinuation{}});
    auto snapshot = std::make_shared<const planetRun::Snapshot>(
        *runIdentity, std::move(sample), std::move(*material), std::move(*mechanics), std::move(layers),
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
