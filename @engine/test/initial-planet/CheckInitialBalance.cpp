#include "CheckInitialBalance.hpp"
#include "RelaxationLimit.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "initial-planet/fn/VerifyCorners.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <cstdio>
#include <limits>

namespace derivean::engine::test {
namespace {
namespace controls = simulation::test::initialControls;

void checkInitialForces(WorkQueue& workers) {
    namespace motion = simulation::motion;
    hydrostatic::Store store;
    const auto run = [&](double limit) {
        return initialPlanet::initializePlanet(store, store.read(), workers, 1, {}, 2, 0, 0., limit);
    };
    constexpr double limit = 1. / 3;
    auto initial = run(limit);
    if (!initial) {
        throw std::runtime_error(initial.error().reason);
    }
    const auto& planet = initial->planet;
    const auto input = controls::prepareControl(initial->parameters, 2);
    const auto target = checkRelaxation(*initial, input);
    auto profile = planet.radial;
    const auto center = std::nextafter(simulation::thermodynamics::forsteriteLaw().maximumPressurePascals,
                                       std::numeric_limits<double>::infinity());
    profile.centralPressurePascals = profile.shells.front().innerPressurePascals = center;
    require(!simulation::initialPlanet::verifyProfileCoverage(input, profile),
            "S07 accepted its own center above the silicate pressure ceiling");
    profile = planet.radial;
    profile.shells.back().temperatureKelvin += 1;
    require(!simulation::initialPlanet::verifyProfileCoverage(input, profile),
            "S07 accepted an altered half-mass temperature");
    require(initial->occupied.size() == 2, "S07 lost its occupied shell totals");
    const auto rebuilt = motion::motionLayout(planet.sample->matter->fields->extents);
    const auto& layout = planet.sample->matter->layout;
    require(rebuilt && layout.coverage.lowerMeters == rebuilt->coverage.lowerMeters &&
                layout.coverage.upperMeters == rebuilt->coverage.upperMeters &&
                layout.cellWidthMeters == rebuilt->cellWidthMeters &&
                layout.maximumReferences == rebuilt->maximumReferences,
            "S07 changed the zero-margin motion index");
    const auto& balance = planet.balance;
    const auto& fields = planet.sample->matter->fields;
    const auto count = fields->extents.size();
    require(count == 80 && balance.corners && balance.pressureForcesNewtons.size() == count &&
                balance.gravityForcesNewtons.size() == count,
            "S07 missing initial acceleration or force columns");

    const auto mesh = motion::connectMotion(*fields);
    const auto gravity = motion::evaluateMotionGravity(fields);
    require(mesh && gravity, "S07 could not reconstruct motion on retained matter");
    const auto shells = simulation::hydrostatic::balance::measureShells(*gravity->mechanics.field, planet.layerByPoint);
    const auto forces = motion::motionForces(*mesh, {planet.material, {}}, *gravity);
    require(shells && shells->size() == 2 && forces, "S07 missing shell scale or motion solve");
    const auto& surface = shells->back();
    const double surfaceGravity =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        surface.enclosedMassKilograms / surface.outerRadiusMeters / surface.outerRadiusMeters;
    double maximumPoint = 0, maximumCorner = 0, maximumAcceleration = 0;
    double minimumPointGravity = std::numeric_limits<double>::infinity();
    double minimumCornerGravity = minimumPointGravity;
    for (std::size_t point = 0; point < count; ++point) {
        const double mass = gravity->mechanics.field->massesKilograms.at(point);
        const auto pressure = balance.pressureForcesNewtons[point];
        const auto weight = balance.gravityForcesNewtons[point];
        const auto& mean = forces->averages.at(point);
        require(pressure == scaleVector(mean.pressureMetersPerSecondSquared, mass) &&
                    weight == scaleVector(mean.gravityMetersPerSecondSquared, mass),
                std::format("S07 point {} projected force pair differs from S10 in newtons", point));
        minimumPointGravity = std::min(minimumPointGravity, computeVectorLength(weight) / mass);
        maximumPoint =
            std::max(maximumPoint, computeVectorLength(addVectors(weight, pressure)) / computeVectorLength(weight));
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const double acceleration =
                computeVectorLength(forces->accelerationMetersPerSecondSquared.at(point)[corner]);
            const bool center = mesh->nodes.at(point)[corner] == mesh->nodes.front().front();
            const auto scale =
                center ? surfaceGravity : computeVectorLength(forces->gravityMetersPerSecondSquared.at(point)[corner]);
            minimumCornerGravity = std::min(minimumCornerGravity, scale);
            maximumCorner = std::max(maximumCorner, acceleration / scale);
            maximumAcceleration = std::max(maximumAcceleration, acceleration);
        }
    }
    require(minimumPointGravity > 0 && minimumCornerGravity > 0, "S07 undefined gravity scale");
    compare(maximumPoint, 0, "S07 relaxed relative point force", target / minimumPointGravity);
    compare(maximumCorner, 0, "S07 relaxed relative corner acceleration", target / minimumCornerGravity);
    compare(maximumAcceleration, 0, "S07 reconstructed peak m/s²", target);
    compare(balance.diagnostics.maximumRelativeForceResidual, maximumPoint, "S07 relative point force");
    compare(balance.corners->maximumRelativeResidual, maximumCorner, "S07 relative corner acceleration");
    compare(balance.corners->maximumAccelerationMetersPerSecondSquared, maximumAcceleration, "S07 maximum corner m/s²");
    const auto& acceleration = forces->accelerationMetersPerSecondSquared;
    const auto& weight = forces->gravityMetersPerSecondSquared;
    const auto exact = simulation::initialPlanet::verifyCorners(acceleration, weight, *shells, maximumCorner);
    const auto lower =
        simulation::initialPlanet::verifyCorners(acceleration, weight, *shells, std::nextafter(maximumCorner, 0.));
    require(exact && !lower && lower.error().contains("corner residual"), "S07 corner threshold was not inclusive");

    auto zeroGravity = weight;
    for (std::size_t point = 0; point < shells->at(1).firstPoint; ++point) {
        zeroGravity[point][0] = {};
    }
    require(simulation::initialPlanet::verifyCorners(acceleration, zeroGravity, *shells, limit).has_value(),
            "S07 rejected a zero gravity center");
    zeroGravity.front()[1] = {};
    require(!simulation::initialPlanet::verifyCorners(acceleration, zeroGravity, *shells, limit),
            "S07 accepted an unresolved noncentral weight");
    const auto rejected = run(std::nextafter(std::max(maximumCorner, maximumPoint), 0.));
    require(!rejected && rejected.error().reason.contains("residual") && store.read() == planet.sample,
            "S07 accepted an excessive force residual or replaced the sample");
    std::printf("S07 %zu points | relative force %.12g, corner %.12g, maximum %.12g m/s², rollback | %s\n", count,
                maximumPoint, maximumCorner, maximumAcceleration, rejected.error().reason.c_str());
}

bool rejectsUnsupported(hydrostatic::Store& store, WorkQueue& workers, simulation::initialPlanet::Parameters parameters,
                        std::size_t shellCount, std::size_t checkShellCount) {
    const auto base = store.read();
    const auto revision = base ? base->matter->fields->revision : 0;
    const auto result = initialPlanet::initializePlanet(store, base, workers, 1, parameters, shellCount, 1, 0., 1. / 6);
    const auto current = store.read();
    const auto nextRevision = current ? current->matter->fields->revision : 0;
    const auto inputs = controls::describe(parameters, shellCount);
    if (result) {
        std::fprintf(
            stderr,
            "S07 %s | revision %llu -> %llu, %zu points, center %.17g Pa, "
            "force residual %.17g, expected rejection before publication\n",
            inputs.c_str(), static_cast<unsigned long long>(revision), static_cast<unsigned long long>(nextRevision),
            result->planet.sample->matter->fields->extents.size(), result->planet.radial.centralPressurePascals,
            result->planet.balance.diagnostics.maximumRelativeForceResidual);
        return false;
    }
    const auto& failure = result.error();
    const auto& reason = failure.reason;
    if (shellCount == 1) {
        require(failure.occurrence.node == simulation::graph::noIndex && reason.contains("shell"), reason);
    } else {
        require(reason.contains(std::format("selected {} shells", shellCount)) &&
                    reason.contains(std::format("check {} shells", checkShellCount)) &&
                    reason.contains("outside occupied range") && reason.contains("component 3") &&
                    reason.contains("q=[0,") && reason.contains(" Pa"),
                inputs + " | " + reason);
    }
    require(current == base && nextRevision == revision, inputs + " changed the retained sample");
    std::printf("S07 %s, revision %llu retained | %s\n", inputs.c_str(), static_cast<unsigned long long>(revision),
                reason.c_str());
    return true;
}

void checkUnsupportedProfiles(const hydrostatic::Store::Sample& sample, WorkQueue& workers) {
    // Use independent stores so a spurious publication exposes every failing input and revision.
    const auto rejectsBoth = [&](simulation::initialPlanet::Parameters parameters, std::size_t shellCount,
                                 std::size_t checkShellCount) {
        hydrostatic::Store empty;
        hydrostatic::Store populated(sample);
        const bool rejectedFirst = rejectsUnsupported(empty, workers, parameters, shellCount, checkShellCount);
        const bool rejectedReplacement =
            rejectsUnsupported(populated, workers, parameters, shellCount, checkShellCount);
        return rejectedFirst && rejectedReplacement;
    };
    const bool single = rejectsBoth(controls::original, 1, 0);
    const bool hot = rejectsBoth({controls::original.massKilograms, 0.30, 0.70, 2500}, 2, 4);
    const bool enriched = rejectsBoth({0.90 * controls::original.massKilograms, 0.31, 0.69, 2400}, 4, 16);
    require(single && hot && enriched, "S07 unsupported profiles must leave empty and populated stores unchanged");
}

void checkRejectedScenarios(hydrostatic::Store& store, WorkQueue& workers) {
    const auto base = store.read();
    const auto revision = base ? base->matter->fields->revision : 0;
    const auto reject = [&](simulation::initialPlanet::Parameters parameters, std::string_view expected) {
        auto result =
            initialPlanet::initializePlanet(store, base, workers, 1, parameters, controls::shellCount, 1, 0, 1. / 6);
        require(!result && store.read() == base && (!base || base->matter->fields->revision == revision),
                "S07 rejected scenario published or replaced matter");
        const auto& reason = result.error().reason;
        require(reason.contains(expected), reason);
        std::printf("S07 revision %llu retained | %s\n", static_cast<unsigned long long>(revision), reason.c_str());
        return reason;
    };
    reject({.ironMassFraction = 0.31}, "sum to one");
    reject({.potentialTemperatureKelvin = 2163}, "Coexistence");
    reject({.potentialTemperatureKelvin = 2501}, "2501 K");
    const auto inventory = controls::prepareControl(controls::original, controls::shellCount).inventory;
    compare(inventory.at(0).kilograms, 1.791651e24, "S07 requested Fe kg", 5.e-16 * 1.791651e24);
    compare(inventory.at(1).kilograms, 4.180519e24, "S07 requested Mg2SiO4 kg", 5.e-16 * 4.180519e24);
    const auto failure = reject(controls::original, "outside occupied range");
    require(failure.contains("component 3") && failure.contains("q=[0, 0.015625]") && failure.contains(" Pa") &&
                failure.contains("J/(kg K)") && failure.contains("shell mass"),
            failure);
}
} // namespace

void checkInitialBalance(hydrostatic::Store& store, WorkQueue& workers, const hydrostatic::Initialization& initial,
                         const simulation::hydrostatic::RadialInput& input, double forceLimit) {
    checkInitialForces(workers);
    checkUnsupportedProfiles(*initial.sample, workers);
    hydrostatic::Store empty;
    checkRejectedScenarios(empty, workers);
    checkRejectedScenarios(store, workers);
    const auto& fields = *initial.sample->matter->fields;
    const auto gravity = initial.balance.mechanics.potentialEnergyJoules;
    const auto verify = [&](const world::MaterialFields& candidate) {
        return initialPlanet::verifyBalance(candidate, input.inventory, initial.radial.shells, gravity);
    };
    const auto balance = verify(fields);
    require(balance.has_value() && balance->silicateMassKilograms == 0 && balance->gravitationalEnergyJoules == gravity,
            "S07 balance lost the pure Fe control or its S05 energy");
    auto altered = fields;
    altered.components.front().kilograms *= 2;
    const auto mass = verify(altered);
    require(!mass && mass.error().contains("kg"), "S07 accepted an altered component total");
    altered.components.front() = fields.components.front();
    altered.internalEnergyJoules.back() *= 2;
    const auto energy = verify(altered);
    require(!energy && energy.error().contains(" J"), "S07 accepted an altered internal energy total");

    // Perturb only the requested total at the last check, after S01, S04, S05 and S06 have succeeded.
    const auto refuse = [&](const auto& candidate, auto inventory, const auto& radial,
                            double gravitationalEnergyJoules) -> std::expected<void, std::string> {
        require(store.read() == initial.sample && candidate.revision == fields.revision + 1,
                "S07 exposed a candidate before its final balance check");
        auto different = inventory.front();
        different.kilograms *= 2;
        auto checked =
            initialPlanet::verifyBalance(candidate, std::span(&different, 1), radial.shells, gravitationalEnergyJoules);
        require(!checked && checked.error().contains("kg"), "S07 accepted the wrong prescribed mass");
        return std::unexpected(checked.error());
    };
    auto replacement =
        hydrostatic::initializePlanet(store, initial.sample, workers, 2, input, 0, 0, forceLimit, refuse);
    require(!replacement && replacement.error().reason.contains("Initial Fe") && store.read() == initial.sample,
            "S07 final balance rejection changed the retained sample");
}
} // namespace derivean::engine::test
