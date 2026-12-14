#include "LegacyChecks.hpp"

#include "calculation-execution/fn/ExecuteSample.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <array>
#include <cstdio>
#include <exception>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
namespace clock = simulation::time;
namespace gravity = simulation::gravity;
namespace graph = simulation::graph;
namespace interval = simulation::interval;
namespace material = simulation::thermodynamics;
namespace thermal = simulation::thermal;
using planetChecks::checked;
using world::MaterialFieldGradient;
using world::MaterialFieldQuantity;
using world::MatterView;

constexpr std::uint64_t revision = 1;
constexpr std::uint64_t runIdentity = 42;
constexpr planetRun::Configuration configuration{42, 0, 2, 0};
constexpr world::SpatialLayout layout{{{-1, -1, -1}, {2, 2, 2}}, 1, 8};
constexpr world::MaterialVolume extent{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};
constexpr world::Vector3Double probe{0.125, 0.125, 0.125};
constexpr MaterialFieldGradient massGradient{MaterialFieldQuantity::componentMass, material::ironComponent, {16, 0, 0}};
constexpr MaterialFieldGradient energyGradient{MaterialFieldQuantity::internalEnergy, 0, {0, 16, 0}};
constexpr MaterialFieldGradient motionGradient{MaterialFieldQuantity::momentumZ, 0, {0, 0, 16}};

void rejected(const auto& result, std::string_view reason, std::string_view operation) {
    require(!result, std::format("{} accepted an unsupported source", operation));
    require(result.error().find(reason) != std::string::npos,
            std::format("{} expected refusal containing '{}', got '{}'", operation, reason, result.error()));
}

world::MaterialPointInput uniformPoint(const thermal::PointLaws& laws) {
    const std::array unitMass{world::ComponentMass{material::ironComponent, 1}};
    const auto state = material::evaluateAtPressureAndTemperature(unitMass, laws.value, 10e9, 1800);
    require(state.has_value(), "cannot construct the reference iron state at 10 GPa and 1800 K");
    const double massKilograms = (1.0 / 6) / state->volumeCubicMeters;
    return {extent, {{material::ironComponent, massKilograms}}, state->internalEnergyJoules * massKilograms, {}};
}

MatterView makeView(const world::MaterialPointInput& uniform, MaterialFieldGradient gradient) {
    auto input = uniform;
    input.fieldGradients.push_back(gradient);
    return checked(world::makeMatterView(std::span(&input, 1), revision, layout));
}

void checkGeometry(const MatterView& uniform, const MatterView& varying) {
    constexpr voxelGrid::VoxelBox box{{0, 0, 0}, {2, 2, 2}};
    const auto original = checked(voxelGrid::buildGeometry(uniform, box));
    const auto changed = checked(voxelGrid::buildGeometry(varying, box));
    require(changed->matter == varying && original->voxelIndices == changed->voxelIndices &&
                !original->voxels.empty() && original->voxels.size() == changed->voxels.size(),
            "a mass gradient at fixed support changed voxel occupancy or lost the source");
    for (std::size_t voxel = 0; voxel < original->voxels.size(); ++voxel) {
        const auto& before = original->voxels[voxel];
        const auto& after = changed->voxels[voxel];
        require(before.index == after.index && before.exposedFaces == after.exposedFaces,
                "a mass gradient at fixed support changed voxel collision faces");
    }
}

using Decision = graph::Field<"decision", graph::Quantity::decision, graph::Scope::interval>;

Decision calculate() {
    return {};
}

using Graph = graph::Graph<graph::Node<"check", "legacy", calculate>>;

struct Bindings {
    using State = execution::WorkingState<std::monostate>;
    bool addGradient;

    std::expected<void, std::string> apply(const Decision&, State& state, const execution::Occurrence&) const {
        if (addGradient) {
            state.points.front().fieldGradients.push_back(motionGradient);
        }
        return {};
    }

    std::expected<void, std::string> validate(const State&, const State&) const {
        return {};
    }
};

void checkExecution(const MatterView& uniform, const MatterView& motion, const clock::SampleTime& time) {
    const auto prepared = clock::prepareDeepTimeSample(time).value();
    WorkQueue queue{1};
    const auto check = [&](const MatterView& matter, bool addGradient, std::string_view reason) {
        seededPlanet::Store store{{matter, time, {}}};
        const auto base = store.read();
        const auto precedingLease = store.begin(base);
        auto attempt = execution::beginSample<Graph>(store, base, prepared, Bindings{addGradient},
                                                     {{1, "legacy", 0, interval::rootInterval(revision)}});
        const auto outcome = execution::executeSample(attempt, queue);
        if (!reason.empty()) {
            require(!outcome && outcome.error().reason.find(reason) != std::string::npos && store.read() == base &&
                        !attempt.published,
                    std::format("S03 must reject {} without publishing or advancing time, got '{}'", reason,
                                outcome ? "success" : outcome.error().reason));
            require(addGradient || store.isActive(precedingLease), "invalid base displaced an active lease");
        } else {
            require(outcome && *outcome == execution::ExecutionStatus::committed && attempt.published == store.read() &&
                        attempt.published->time == prepared.after &&
                        attempt.published->matter->fields->revision == revision + 1,
                    "S03 no longer commits a homogeneous sample");
        }
    };
    check(motion, false, "cannot evolve matter with spatial gradients");
    check(uniform, true, "projection contains unsupported spatial gradients");
    check(uniform, false, {});
}

void checkArchiveAndPublication(const MatterView& uniform, const MatterView& varying, const clock::SampleTime& time,
                                const thermal::ThermodynamicView& reading, const gravity::GravityView& field,
                                const world::SurfaceReference& reference, const thermal::ThermodynamicView& moving) {
    planetArchive::Archive archive{{runIdentity, configuration.seed, simulation::initialMixing::algorithmVersion, 0},
                                   uniform->fields,
                                   time,
                                   {0},
                                   {}};
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto restored = checked(planetArchive::decodeArchive(bytes));
    compareMatter(*restored.matter, *uniform->fields);
    require(checked(planetArchive::encodeArchive(restored)) == bytes, "homogeneous archive changed on re-encode");
    archive.matter = varying->fields;
    rejected(planetArchive::encodeArchive(archive), "cannot preserve spatial material gradients", "archive encoding");
    rejected(planetRestoration::restoreInventory(*varying->fields), "cannot preserve spatial material gradients",
             "inventory restoration");

    auto snapshot = std::make_shared<planetRun::Snapshot>(
        runIdentity,
        std::make_shared<const seededPlanet::Store::Sample>(seededPlanet::Store::Sample{uniform, time, {}}),
        *reading->states.value, checked(gravity::gravityMechanics(field)), std::vector<std::size_t>{0}, reference);
    require(planetRun::verifyPublication<planetRun::Snapshot>(snapshot, runIdentity, revision, time).has_value(),
            "planet publication stopped accepting uniform matter");
    snapshot->sample =
        std::make_shared<const seededPlanet::Store::Sample>(seededPlanet::Store::Sample{varying, time, {}});
    snapshot->mechanics = checked(gravity::gravityMechanics(checked(gravity::assembleGravityField(varying->fields))));
    snapshot->reference = checked(world::measureSurfaceReference(varying));
    rejected(planetRun::verifyPublication<planetRun::Snapshot>(snapshot, runIdentity, revision, time),
             "cannot retain spatial gradients", "planet publication");
    const planetRun::Status status{runIdentity, configuration, 0, planetRun::Phase::paused, {}, snapshot};
    rejected(planetRestoration::encode(status), "cannot preserve spatial material gradients", "planet save");
    rejected(planetView::project({varying, *moving->states.value, snapshot->mechanics, snapshot->reference}, {}, 1),
             "homogeneous material fields", "legacy planet projection");
}

void checkConsumers(const thermal::PointLaws& laws) {
    const auto point = uniformPoint(laws);
    const auto uniform = checked(world::makeMatterView(std::span(&point, 1), revision, layout));
    const auto mass = makeView(point, massGradient);
    const auto energy = makeView(point, energyGradient);
    const auto motion = makeView(point, motionGradient);
    const auto zero = makeView(point, {MaterialFieldQuantity::momentumZ, 0, {}});
    for (const auto& matter : {mass, energy, motion, zero}) {
        compareMatter(*matter->fields, *uniform->fields);
        require(matter->fields != uniform->fields, "distinct source must not alias the original fields pointer");
    }
    const auto changedSample = checked(world::sampleMaterialField(*mass->fields, 0, probe));
    const auto originalSample = checked(world::sampleMaterialField(*uniform->fields, 0, probe));
    compare(changedSample.densityKilogramsPerCubicMeter, originalSample.densityKilogramsPerCubicMeter - 2,
            "nonzero local iron density change in kg/m^3");
    require(!world::hasMaterialFieldGradients(*zero->fields), "zero gradient lost the homogeneous path");

    const auto original = checked(thermal::readThermodynamics(laws, uniform->fields));
    const auto moving = checked(thermal::readThermodynamics(laws, motion->fields));
    const auto* originalState = thermal::stateAt(original, uniform->fields, 0);
    const auto* movingState = thermal::stateAt(moving, motion->fields, 0);
    require(originalState && movingState && !thermal::stateAt(original, motion->fields, 0),
            "S04 must bind thermodynamics to the exact sources even when the totals and temperature agree");
    compare(movingState->temperatureKelvin, originalState->temperatureKelvin,
            "S04 temperature for motion gradient in K");
    compare(movingState->pressurePascals, originalState->pressurePascals, "S04 pressure for motion gradient in Pa");
    for (const auto& matter : {mass, energy}) {
        rejected(thermal::readThermodynamics(laws, matter->fields), "requires uniform component", "S04 thermodynamics");
        const auto rebound = std::make_shared<const thermal::ThermodynamicReading>(matter->fields, original->states);
        require(!thermal::stateAt(rebound, matter->fields, 0), "relabelled S04 column hid a gradient");
    }

    const auto field = checked(gravity::assembleGravityField(uniform->fields));
    const auto originalGravity = checked(gravity::gravityAt(field, probe));
    const auto reference = checked(world::measureSurfaceReference(uniform));
    for (const auto& matter : {motion, energy, zero}) {
        const auto unchanged = checked(gravity::assembleGravityField(matter->fields));
        const auto reading = checked(gravity::gravityAt(unchanged, probe));
        require(unchanged->fields == matter->fields &&
                    reading.accelerationMetersPerSecondSquared == originalGravity.accelerationMetersPerSecondSquared &&
                    reading.potentialJoulesPerKilogram == originalGravity.potentialJoulesPerKilogram,
                "S05 must support unchanged mass distribution while binding its exact source");
        const auto otherReference = checked(world::measureSurfaceReference(matter));
        require(otherReference.fields == matter->fields &&
                    otherReference.centerOfMassMeters == reference.centerOfMassMeters &&
                    otherReference.radiusMeters == reference.radiusMeters,
                "a change outside mass density must not move the surface reference");
    }
    rejected(gravity::assembleGravityField(mass->fields), "requires uniform mass density", "S05 field assembly");
    auto unknown = std::make_shared<world::MaterialFields>(*energy->fields);
    unknown->fieldGradients.front().quantity = static_cast<MaterialFieldQuantity>(-1);
    rejected(thermal::readThermodynamics(laws, unknown), "requires uniform component", "S04 unknown gradient");
    rejected(gravity::assembleGravityField(unknown), "requires uniform mass density", "S05 unknown gradient");
    rejected(world::measureSurfaceReference(mass), "requires uniform mass density", "surface reference");
    auto changedInput = point;
    changedInput.fieldGradients.push_back(motionGradient);
    rejected(gravity::binding::validateProjection(field, std::span(&changedInput, 1)), "unsupported spatial gradients",
             "reuse of derived S05 columns");
    rejected(simulation::initialMixing::verify(*uniform->fields, *motion->fields), "spatial gradients", "S08 exchange");
    rejected(simulation::initialMixing::inventories(*motion->fields, *original->states.value),
             "requires homogeneous matter at rest", "S08 cached material");

    checkGeometry(uniform, mass);
    const auto time = clock::deepTimeBoundary(0, configuration.stepCount).value();
    checkExecution(uniform, motion, time);
    checkArchiveAndPublication(uniform, motion, time, original, field, reference, moving);
}
} // namespace

bool checkSpatialLegacy() try {
    checkConsumers(thermal::PointLaws{{material::ironLaw()}});
    std::puts("S09d legacy consumers | same-revision gradients, stale columns and homogeneous controls PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09d legacy consumers failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
