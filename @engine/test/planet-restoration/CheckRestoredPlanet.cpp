#include "CheckRestoredPlanet.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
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
    namespace thermal = simulation::thermodynamics;
    const std::array components{world::ComponentMass{thermal::ironComponent, 1e12}};
    const std::array laws{thermal::ironLaw()};
    const auto iron = thermal::evaluateAtPressureAndTemperature(components, laws, 1e9, 1000);
    require(iron.has_value(), "cannot prepare the S04 iron control");
    const simulation::hydrostatic::GeometryLayer shell{components, iron->volumeCubicMeters, iron->internalEnergyJoules};
    const std::array shells{shell, shell, shell, shell};
    auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, 0, 0);
    require(geometry.has_value(), "cannot build a 200-support control");
    const auto source = checked(world::makeMatterView(geometry->points, 2, geometry->layout));
    const auto& first = geometry->points.front().extent;
    const auto neighbor = std::ranges::find_if(geometry->points, [&](const world::MaterialPointInput& point) {
        return std::ranges::count_if(first.cornersMeters,
                                     [&](world::Vector3Double corner) {
                                         return std::ranges::contains(point.extent.cornersMeters, corner);
                                     }) == 3 &&
               point.extent.cornersMeters.front() == world::Vector3Double{};
    });
    require(neighbor != geometry->points.end(), "no adjacent support in the central layer");
    const auto second = static_cast<std::uint32_t>(neighbor - geometry->points.begin());
    const auto refined = checked(world::refineMatter(source, std::array{std::uint32_t{0}, second}));
    auto layers = std::move(geometry->layerByPoint);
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
    wrongBalanceFields->components[wrongBalanceFields->componentOffsets[200]].kilograms *= 1.01;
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

    auto movingStatus = status;
    auto movingSnapshot = std::make_shared<planetRun::Snapshot>(snapshot);
    auto movingSample = std::make_shared<seededPlanet::Store::Sample>(*snapshot.sample);
    auto movingMatter = std::make_shared<world::MatterSnapshot>(*snapshot.sample->matter);
    movingMatter->fields = moving.matter;
    movingSample->matter = std::move(movingMatter);
    movingSnapshot->sample = std::move(movingSample);
    movingStatus.snapshot = std::move(movingSnapshot);
    const auto rejectedCapture = planetRestoration::encode(movingStatus);
    require(!rejectedCapture && rejectedCapture.error().contains("Production planet point 0 must be at rest"),
            "production capture accepted opposing local impulses");

    auto missingChild = archive;
    auto missingChildFields = std::make_shared<world::MaterialFields>(*archive.matter);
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
