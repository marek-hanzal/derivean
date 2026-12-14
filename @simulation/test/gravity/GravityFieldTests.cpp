#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/ControlVolumes.hpp"
#include <limits>
#include <numbers>
#include <type_traits>

namespace derivean::simulation::test {
namespace {

using gravity::assembleGravityField;
using gravity::GravityView;
using world::MaterialFields;

static_assert(
    !std::is_constructible_v<gravity::GravityField, std::shared_ptr<const MaterialFields>, std::vector<double>>);

void checkAssembly(int& failures) {
    const auto missing = assembleGravityField({});
    requireSimulationCondition(failures, !missing && !missing.error().empty(), "missing inventory has no gravity");

    auto inputs = separatedLayers();
    inputs.front().components = {{7, 1}, {5, 1}, {1, 0x1p53}, {3, 0}};
    const auto inventory = world::makeMatterView(inputs, 9, controlLayout).value();
    const auto field = assembleGravityField(inventory->fields).value();
    requireSimulationCondition(failures,
                               field->fields == inventory->fields && field->massesKilograms.size() == inputs.size(),
                               "field retains the original S01 columns and one mass per extent");
    requireSimulationNear(failures, "2^53 + 0 + 1 + 1 kg in component order", field->massesKilograms.front(),
                          0x1p53 + 2, 0.5, "kg");

    const auto reject = [&](const char* description, auto damage) {
        auto malformed = std::make_shared<MaterialFields>(*field->fields);
        damage(*malformed);
        const auto result = assembleGravityField(std::move(malformed));
        requireSimulationCondition(failures, !result && !result.error().empty(), description);
    };
    reject("missing offsets", [](MaterialFields& fields) {
        fields.componentOffsets.clear();
    });
    reject("component range past storage", [](MaterialFields& fields) {
        ++fields.componentOffsets.back();
    });
    reject("backwards component range", [](MaterialFields& fields) {
        fields.componentOffsets[2] = 1;
    });
    reject("truncated inventory", [](MaterialFields& fields) {
        fields.momentumKilogramMetersPerSecond.pop_back();
    });
    reject("repeated component key", [](MaterialFields& fields) {
        fields.components[1].component = 1;
    });
    reject("negative mass hidden by positive total", [](MaterialFields& fields) {
        fields.components[1].kilograms = -1;
    });
    reject("non-finite mass", [](MaterialFields& fields) {
        fields.components[0].kilograms = std::numeric_limits<double>::infinity();
    });
    reject("zero mass", [](MaterialFields& fields) {
        fields.componentOffsets[1] = 0;
    });
    reject("zero volume", [](MaterialFields& fields) {
        fields.extents.front() = {};
    });
    reject("non-finite geometry", [](MaterialFields& fields) {
        fields.extents.front().cornersMeters[0].coordinateX = std::numeric_limits<double>::quiet_NaN();
    });
}

void checkAvailability(int& failures) {
    const auto empty = assembleGravityField(world::assembleMaterialFields({}, 0).value()).value();
    const auto zero = gravity::gravityAt(empty, {3, 5, 7}).value();
    requireSimulationCondition(failures,
                               zero.potentialJoulesPerKilogram == 0 &&
                                   zero.accelerationMetersPerSecondSquared == world::Vector3Double{},
                               "empty source gives zero at a finite probe");
    const auto vacuum = gravity::gravityMechanics(empty).value();
    requireSimulationCondition(failures,
                               vacuum.field == empty && vacuum.volumes.empty() && vacuum.potentialEnergyJoules == 0,
                               "empty source has zero gravitational energy and no bodies");
    const auto noBodies = gravity::gravityMechanics({});
    requireSimulationCondition(failures, !noBodies && !noBodies.error().empty(),
                               "missing field cannot supply mechanics");
    const auto missing = gravity::gravityAt({}, {});
    requireSimulationCondition(failures, !missing && !missing.error().empty(), "a missing probe result is unavailable");
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        const auto rejected = gravity::gravityAt(empty, {0, invalid, 0});
        requireSimulationCondition(failures, !rejected && !rejected.error().empty(),
                                   "reject non-finite probe even in vacuum");
    }
}

ControlPoints gravityCube(double leftMeters) {
    ControlPoints points;
    appendLayer(
        points, leftMeters, 1,
        [](double) {
            return 0.;
        },
        [](double) {
            return 1.;
        },
        [](world::MaterialVolume extent) {
            return world::MaterialPointInput{extent, {{2, 700}, {1, 300}}, -500, {2, 4, 8}};
        });
    return points;
}

void checkIsolatedVolume(int& failures) {
    auto points = gravityCube(0);
    points.resize(1);
    const auto inventory = world::makeMatterView(points, 8, controlLayout).value();
    const auto field = assembleGravityField(inventory->fields).value();
    const auto mechanics = gravity::gravityMechanics(field).value();
    requireSimulationCondition(failures, mechanics.field == field && mechanics.volumes.size() == 1,
                               "isolated tetrahedron keeps the source field and the S01 point index");
    const auto& volume = mechanics.volumes.at(0);
    const auto probe = gravity::gravityAt(field, volume.centroidMeters).value();
    const world::Vector3Double zero{};
    requireSimulationCondition(failures,
                               volume.forceNewtons == zero && volume.torqueAboutCentroidNewtonMeters == zero &&
                                   volume.meanAccelerationMetersPerSecondSquared == zero,
                               "zero net self force, torque and mean acceleration");
    requireSimulationCondition(failures, probe.accelerationMetersPerSecondSquared != zero,
                               "a nonsymmetric tetrahedron has a distinct point reading at its centroid");
    requireSimulationCondition(failures,
                               mechanics.potentialEnergyJoules == volume.selfEnergyJoules &&
                                   volume.selfEnergyJoules < 0 &&
                                   inventory->fields->internalEnergyJoules.front() == -500,
                               "self energy counted once and kept separate from internal energy");
}

void checkSuperposition(int& failures) {
    auto positive = gravityCube(0).front();
    positive.components = {{1, 0x1p60}};
    auto negative = positive;
    for (auto& corner : negative.extent.cornersMeters) {
        corner = world::scaleVector(corner, -1);
    }
    auto small = gravityCube(1).front();
    small.components = {{1, 1}};
    const auto atOrigin = [](const ControlPoints& points) {
        const auto inventory = world::makeMatterView(points, 11, controlLayout).value();
        return gravity::gravityAt(assembleGravityField(inventory->fields).value(), {});
    };
    // Each small component is below half a spacing of the corresponding large component.
    const auto smallOnly = atOrigin({small}).value().accelerationMetersPerSecondSquared;
    const auto total = atOrigin({positive, small, negative}).value().accelerationMetersPerSecondSquared;
    requireSimulationCondition(failures, smallOnly != world::Vector3Double{} && total == smallOnly,
                               "1 kg source survives cancellation between two reflected 2^60 kg sources");

    small.components.front().kilograms = std::numeric_limits<double>::denorm_min();
    small.momentumKilogramMetersPerSecond = {};
    const auto lost = atOrigin({positive, small});
    requireSimulationCondition(failures, !lost && lost.error().contains("source 1"),
                               "unrepresentable second source rejects the entire sum and identifies the point");
}

void checkCube(int& failures, const GravityView& field, double directionX) {
    // Independent rectangular integrals and roundoff scales are derived in docs/gravity.md.
    constexpr double densityKilogramsPerCubicMeter = 6000;
    constexpr double sideMeters = 1;
    constexpr double accelerationScale = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                         densityKilogramsPerCubicMeter * sideMeters;
    constexpr double potentialScale = accelerationScale * sideMeters;
    constexpr double tolerance = 256 * std::numeric_limits<double>::epsilon();
    const double oppositeFace = 2 * std::asinh(1 / std::sqrt(2.0)) - std::numbers::pi / 6;
    const double cornerAcceleration = accelerationScale * (2 * std::asinh(1.0) - oppositeFace);
    const auto corner = gravity::gravityAt(field, {}).value();
    const auto center = gravity::gravityAt(field, {directionX * 0.5, 0.5, 0.5}).value();
    const auto label = directionX > 0 ? "cube [0,1] m on X" : "cube [-1,0] m on X";
    requireSimulationNear(failures, label, corner.potentialJoulesPerKilogram, -1.5 * oppositeFace * potentialScale,
                          tolerance * potentialScale, "J/kg at origin");
    requireSimulationNear(failures, label, center.potentialJoulesPerKilogram, -3 * oppositeFace * potentialScale,
                          tolerance * potentialScale, "J/kg at center");
    const auto acceleration = corner.accelerationMetersPerSecondSquared;
    requireSimulationNear(failures, label, acceleration.coordinateX, directionX * cornerAcceleration,
                          tolerance * accelerationScale, "m/s^2 X at origin");
    requireSimulationNear(failures, label, acceleration.coordinateY, cornerAcceleration, tolerance * accelerationScale,
                          "m/s^2 Y at origin");
    requireSimulationNear(failures, label, acceleration.coordinateZ, cornerAcceleration, tolerance * accelerationScale,
                          "m/s^2 Z at origin");
    requireSimulationNear(failures, label, world::computeVectorLength(center.accelerationMetersPerSecondSquared), 0,
                          tolerance * accelerationScale, "m/s^2 at center");
}

void checkIdentity(int& failures) {
    const auto original = world::makeMatterView(gravityCube(0), 17, controlLayout).value();
    const auto field = assembleGravityField(original->fields).value();
    const auto prior = gravity::gravityAt(field, {}).value();
    const auto rebuilt = world::rebuildIndex(original, {{{-16, -16, -16}, {16, 16, 16}}, 2, 1000}).value();
    const auto reindexed = assembleGravityField(rebuilt->fields).value();
    const auto repeated = gravity::gravityAt(reindexed, {}).value();
    requireSimulationCondition(
        failures,
        reindexed->fields == field->fields && prior.potentialJoulesPerKilogram == repeated.potentialJoulesPerKilogram &&
            prior.accelerationMetersPerSecondSquared == repeated.accelerationMetersPerSecondSquared,
        "changing index extent and cell size preserves identity and exact field");
    const auto moved =
        assembleGravityField(world::makeMatterView(gravityCube(-1), 17, controlLayout).value()->fields).value();
    requireSimulationCondition(failures,
                               moved->fields != field->fields && moved->fields->revision == field->fields->revision,
                               "separate candidates sharing revision 17 have distinct sources");
    checkCube(failures, moved, -1);
    checkCube(failures, field, 1);

    const auto exterior = gravity::gravityAt(field, {4, 0.5, 0.5}).value();
    requireSimulationCondition(failures,
                               exterior.potentialJoulesPerKilogram < 0 &&
                                   exterior.accelerationMetersPerSecondSquared.coordinateX < 0,
                               "at (4,0.5,0.5) m outside the index the cube still attracts toward negative X");
}

} // namespace

void checkGravityRefinement(int& failures);
void checkSlenderGravity(int& failures);

int runGravityFieldTests() {
    int failures = 0;
    checkAssembly(failures);
    checkAvailability(failures);
    checkIsolatedVolume(failures);
    checkIdentity(failures);
    checkSuperposition(failures);
    checkGravityRefinement(failures);
    checkSlenderGravity(failures);
    return failures;
}
} // namespace derivean::simulation::test
