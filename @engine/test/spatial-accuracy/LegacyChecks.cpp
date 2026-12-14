#include "LegacyChecks.hpp"

#include "LegacyExecution.hpp"
#include "PlanetVolumeChecks.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/schema/Snapshot.hpp"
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
#include <bit>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
namespace clock = simulation::time;
namespace gravity = simulation::gravity;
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

void checkArchive(const MatterView& matter, const clock::SampleTime& time) {
    const auto& fields = *matter->fields;
    const planetArchive::Metadata metadata{runIdentity, configuration.seed, simulation::initialMixing::algorithmVersion,
                                           0, configuration.mixingAmplitude};
    const planetArchive::Archive archive{metadata, matter->fields, time, {0}, {}};
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto restored = checked(planetArchive::decodeArchive(bytes));
    compareMatter(*restored.matter, fields);
    const auto& ranges = fields.fieldGradientRanges;
    const auto& gradients = fields.fieldGradients;
    require(restored.matter->fieldGradientRanges.size() == ranges.size() &&
                restored.matter->fieldGradients.size() == gradients.size(),
            "archive v2 lost a gradient or its owning range");
    for (std::size_t index = 0; index < ranges.size(); ++index) {
        const auto& [point, offset, count] = ranges[index];
        const auto& [restoredPoint, restoredOffset, restoredCount] = restored.matter->fieldGradientRanges[index];
        require(point == restoredPoint && offset == restoredOffset && count == restoredCount,
                std::format("archive v2 changed gradient range {}", index));
    }
    const auto derivativeBits = [](world::Vector3Double value) {
        return std::array{std::bit_cast<std::uint64_t>(value.coordinateX),
                          std::bit_cast<std::uint64_t>(value.coordinateY),
                          std::bit_cast<std::uint64_t>(value.coordinateZ)};
    };
    for (std::size_t index = 0; index < gradients.size(); ++index) {
        const auto& [quantity, component, derivative] = gradients[index];
        const auto& [restoredQuantity, restoredComponent, restoredDerivative] = restored.matter->fieldGradients[index];
        require(
            quantity == restoredQuantity && component == restoredComponent &&
                derivativeBits(derivative) == derivativeBits(restoredDerivative),
            std::format("archive v2 changed gradient {} (quantity {}, component {}, derivative per meter: {}, {}, {})",
                        index, static_cast<int>(quantity), component, derivative.coordinateX, derivative.coordinateY,
                        derivative.coordinateZ));
    }
    require(checked(planetArchive::encodeArchive(restored)) == bytes, "archive v2 changed on re-encode");
}

void checkPublication(const MatterView& varying, const clock::SampleTime& time,
                      const thermal::ThermodynamicView& moving) {
    const auto candidate =
        std::make_shared<const seededPlanet::Store::Sample>(seededPlanet::Store::Sample{varying, time, {}});
    const auto mechanics = checked(gravity::gravityMechanics(checked(gravity::assembleGravityField(varying->fields))));
    const auto surface = checked(world::measureSurfaceReference(varying));
    const auto snapshot = std::make_shared<const planetRun::Snapshot>(runIdentity, candidate, *moving->states.value,
                                                                      mechanics, std::vector<std::size_t>{0}, surface);
    const auto published =
        checked(planetRun::verifyPublication<planetRun::Snapshot>(snapshot, runIdentity, revision, time));
    const planetView::Source source{*published};
    const auto reading = checked(planetView::inspect(source, {probe}));
    require(reading.material && reading.state && reading.velocityMetersPerSecond && !reading.acceleration,
            "a momentum gradient must preserve S04 and site velocity without inventing acceleration");
    // The 1/6 m³ tetrahedron has centroid Z = 1/4 m. The affine trace at Z = 1/8 m is -2 kg/(m² s).
    // Allow four binary64 roundoffs for the equivalent density and reciprocal evaluations.
    const auto expected = -2 / (6 * varying->fields->components.front().kilograms);
    compare(reading.velocityMetersPerSecond->coordinateZ, expected, "S01 affine Z velocity in m/s",
            4 * std::numeric_limits<double>::epsilon() * std::abs(expected));
    const auto local = preparePlanetVolume(varying, {{0, 0, 0}, {0.25, 0.25, 0.25}}, "affine");
    checkPlanetVolume(varying, local, {{0.0625, 0.0625, 0.0625}, {0.1875, 0.1875, 0.1875}}, 0.125, {0}, "affine");
    planetView::View view{.layer = planetView::Layer::speed, .selection = planetView::Selection{probe}};
    view.section = checked(planetView::makeSection(source, view, 0));
    const auto cut = checked(planetView::project(source, view, 1));
    require(cut.section && cut.section->patches.size() == 1, "the zero-mean moving volume disappeared from the cut");
    compare(cut.valuesByPoint.at(0), 0, "magnitude of mean velocity in m/s");
    rejected(planetView::project({varying, *moving->states.value, mechanics, surface}, view, 1),
             "missing or unrelated thermodynamic measurements", "projection with a detached S04 column");
}

void checkHiddenGradient(const MatterView& matter, const thermal::ThermodynamicView& original) {
    constexpr std::string_view reason = "uniform component and internal energy densities";
    try {
        const planetRun::MaterialColumn column{matter->fields, *original->states.value};
        throw std::runtime_error("a copied S04 column hid a thermal gradient");
    } catch (const std::invalid_argument& failure) {
        require(std::string_view{failure.what()}.contains(reason), failure.what());
    }
    // A nonuniform mass density cannot even supply S05. Check the first refusal independently of later bindings.
    const simulation::gravity::GravityMechanics absent{};
    const planetView::Source source{matter, *original->states.value, absent, {}};
    rejected(planetView::inspect(source, {probe}), reason, "inspection of a hidden thermal gradient");
    rejected(planetView::project(source, {}, 1), reason, "projection of a hidden thermal gradient");
}

void checkConsumers(const thermal::PointLaws& laws) {
    const auto point = uniformPoint(laws);
    const auto uniform = checked(world::makeMatterView(std::span(&point, 1), revision, layout));
    const auto mass = makeView(point, massGradient);
    const auto energy = makeView(point, energyGradient);
    const auto motion = makeView(point, motionGradient);
    for (const auto& matter : {mass, energy, motion}) {
        compareMatter(*matter->fields, *uniform->fields);
        require(matter->fields != uniform->fields, "distinct source must not alias the original fields pointer");
    }
    const auto changedSample = checked(world::sampleMaterialField(*mass->fields, 0, probe));
    compare(changedSample.densityKilogramsPerCubicMeter, 6 * point.components.front().kilograms - 2,
            "nonzero local iron density change in kg/m^3");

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
        checkHiddenGradient(matter, original);
        rejected(thermal::readThermodynamics(laws, matter->fields), "requires uniform component", "S04 thermodynamics");
        const auto rebound = std::make_shared<const thermal::ThermodynamicReading>(matter->fields, original->states);
        require(!thermal::stateAt(rebound, matter->fields, 0), "relabelled S04 column hid a gradient");
    }

    const auto field = checked(gravity::assembleGravityField(uniform->fields));
    const auto originalGravity = checked(gravity::gravityAt(field, probe));
    const auto reference = checked(world::measureSurfaceReference(uniform));
    for (const auto& matter : {motion, energy}) {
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

    checkGeometry(uniform, mass);
    const auto time = clock::deepTimeBoundary(0, configuration.stepCount).value();
    checkLegacyExecution(uniform, motion, time);
    for (const auto& matter : {uniform, mass, energy, motion}) {
        checkArchive(matter, time);
    }
    checkPublication(motion, time, moving);
}
} // namespace

bool checkSpatialLegacy() try {
    checkConsumers(thermal::PointLaws{{material::ironLaw()}});
    std::puts("S09d legacy consumers | archive v2, affine motion and hidden thermal gradients PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09d legacy consumers failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
