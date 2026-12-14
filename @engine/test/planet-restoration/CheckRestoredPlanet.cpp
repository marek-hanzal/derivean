#include "CheckRestoredPlanet.hpp"
#include "ProductionControl.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;

void rejects(const planetArchive::Archive& archive, std::string_view expected) {
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto restored = planetRestoration::decode(bytes, 2);
    require(!restored && restored.error().contains(expected),
            std::format("expected '{}', got '{}'", expected,
                        restored ? "successful publication candidate" : restored.error()));
}

planetArchive::Archive partitionedPlanet() {
    auto geometry = productionControlGeometry();
    const auto source = checked(world::makeMatterView(geometry.points, 2, geometry.layout));
    const auto& first = geometry.points.front().extent;
    const auto neighbor = std::ranges::find_if(geometry.points, [&](const world::MaterialPointInput& point) {
        return std::ranges::count_if(first.cornersMeters,
                                     [&](world::Vector3Double corner) {
                                         return std::ranges::contains(point.extent.cornersMeters, corner);
                                     }) == 3 &&
               point.extent.cornersMeters.front() == world::Vector3Double{};
    });
    require(neighbor != geometry.points.end(), "no adjacent support in the central layer");
    const auto second = static_cast<std::uint32_t>(neighbor - geometry.points.begin());
    const auto refined = checked(world::refineMatter(source, std::array{std::uint32_t{0}, second}));
    auto layers = std::move(geometry.layerByPoint);
    layers.resize(refined.matter->fields->extents.size());
    for (const auto& change : refined.changes) {
        for (const auto child : change.childPoints) {
            layers[child] = layers[change.ancestorPoint];
        }
    }
    return {{1, 42, 1, 0, 0.125},
            refined.matter->fields,
            simulation::time::deepTimeBoundary(1, 16).value(),
            std::move(layers),
            {}};
}
} // namespace

void checkRestoredPlanet() {
    auto archive = partitionedPlanet();
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto status = checked(planetRestoration::decode(bytes, 1, 1));
    const auto& snapshot = *status.snapshot;
    const auto& restored = snapshot.sample->matter;
    require(status.runIdentity == 2 && snapshot.runIdentity == 2 && status.origin && status.origin->runIdentity == 1 &&
                status.origin->revision == 2 && status.origin->time == archive.time &&
                status.phase == planetRun::Phase::paused && status.targetStep == 1 &&
                status.configuration.mixingAmplitude == archive.metadata.mixingAmplitude,
            "restored planet needs a fresh identity, the original configuration and exact saved boundary");
    require(snapshot.layerByPoint == archive.layerByPoint && snapshot.initialPointCount == 200 &&
                restored->fields->extents.size() == archive.matter->extents.size() &&
                restored->fields->extents.size() >= 202 && restored->layout.maximumReferences == 27 * 200,
            "load must preserve actual owners and the initial resolution independently, including the spatial budget");
    require(snapshot.material.belongsTo(restored->fields) &&
                snapshot.material.size() == restored->fields->extents.size() &&
                snapshot.mechanics.field->fields == restored->fields &&
                snapshot.mechanics.volumes.size() == restored->fields->extents.size() &&
                snapshot.reference.fields == restored->fields,
            "the restored S04, S05 and surface columns must share the restored S01 fields");

    archive.metadata.originRunIdentity = status.runIdentity;
    require(checked(planetRestoration::encode(status)) == checked(planetArchive::encodeArchive(archive)),
            "capture after load changed authoritative inventory, owner order or exact clock bits");

    auto wrongOrigin = archive;
    wrongOrigin.metadata.surfaceRefinements = 1;
    rejects(wrongOrigin, "800 initial supports");

    auto wrongLayer = archive;
    wrongLayer.layerByPoint[200] = 1;
    rejects(wrongLayer, "disagree on layer, component density or internal energy density");

    auto wrongBalance = archive;
    auto wrongBalanceFields = std::make_shared<world::MaterialFields>(*archive.matter);
    // Keep the global mass of Fe to isolate the broken sibling relation.
    auto& childIron = wrongBalanceFields->components[wrongBalanceFields->componentOffsets[200]].kilograms;
    const double movedKilograms = childIron / 1024;
    childIron += movedKilograms;
    wrongBalanceFields->components[wrongBalanceFields->componentOffsets[199]].kilograms -= movedKilograms;
    wrongBalance.matter = std::move(wrongBalanceFields);
    rejects(wrongBalance, "disagree on layer, component density or internal energy density");

    auto moving = archive;
    auto movingFields = std::make_shared<world::MaterialFields>(*archive.matter);
    constexpr std::uint32_t firstAppendedChild = 200;
    constexpr double metersPerSecond = 1;
    const auto kilograms = world::pointProperties(*movingFields, firstAppendedChild).massKilograms;
    const auto momentum = world::Vector3Double{kilograms * metersPerSecond, 0, 0};
    movingFields->momentumKilogramMetersPerSecond[firstAppendedChild] = momentum;
    moving.matter = movingFields;
    const auto movingBytes = checked(planetArchive::encodeArchive(moving));
    const auto movingInventory = checked(planetArchive::decodeArchive(movingBytes));
    require(movingInventory.matter->momentumKilogramMetersPerSecond[firstAppendedChild] == momentum,
            "the general archive must retain nonzero momentum");
    rejects(moving, "Production planet point 200 must be at rest");
    movingFields = std::make_shared<world::MaterialFields>(*moving.matter);
    constexpr std::uint32_t firstRetainedChild = 0;
    const auto separation = world::subtractVectors(world::volumeCentroid(movingFields->extents[firstAppendedChild]),
                                                   world::volumeCentroid(movingFields->extents[firstRetainedChild]));
    const auto transverse = world::normalizeVector(world::computeCrossProduct(separation, {0, 0, 1}));
    const auto impulse = world::scaleVector(transverse, kilograms * metersPerSecond);
    require(world::computeVectorLength(world::computeCrossProduct(separation, impulse)) > 0,
            "opposite sibling impulses must carry nonzero angular momentum");
    movingFields->momentumKilogramMetersPerSecond[firstAppendedChild] = impulse;
    movingFields->momentumKilogramMetersPerSecond[firstRetainedChild] = world::scaleVector(impulse, -1);
    moving.matter = movingFields;
    rejects(moving, "Production planet point 0 must be at rest");

    const auto rejectedCapture = planetRestoration::encode(captureWithFields(status, moving.matter));
    require(!rejectedCapture && rejectedCapture.error().contains("Production planet point 0 must be at rest"),
            "production capture accepted opposing local impulses");

    auto missingChild = archive;
    auto missingChildFields = std::make_shared<world::MaterialFields>(*archive.matter);
    // Keep the missing owner's stock in an untouched point so only the geometry is incomplete.
    const auto missingAmounts = world::pointComponents(*archive.matter, archive.matter->extents.size() - 1);
    const auto recipient = missingChildFields->componentOffsets[199];
    for (std::size_t component = 0; component < missingAmounts.size(); ++component) {
        missingChildFields->components[recipient + component].kilograms += missingAmounts[component].kilograms;
    }
    missingChildFields->extents.pop_back();
    missingChildFields->internalEnergyJoules.pop_back();
    missingChildFields->momentumKilogramMetersPerSecond.pop_back();
    missingChildFields->componentOffsets.pop_back();
    missingChildFields->components.resize(missingChildFields->componentOffsets.back());
    missingChild.matter = std::move(missingChildFields);
    missingChild.layerByPoint.pop_back();
    rejects(missingChild, "Incomplete S09f partition of the two incident supports");

    auto falseRelation = archive;
    auto falseRelationFields = std::make_shared<world::MaterialFields>(*archive.matter);
    falseRelationFields->extents[200].cornersMeters[0].coordinateX += 0.125;
    falseRelation.matter = std::move(falseRelationFields);
    rejects(falseRelation, "Missing S09e sibling or invalid child geometry");
}
} // namespace derivean::engine::test
