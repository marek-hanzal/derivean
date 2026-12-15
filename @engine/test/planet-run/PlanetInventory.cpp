#include "PlanetInventory.hpp"
#include "RunExpectations.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "seeded-planet/Gravity.hpp"
#include "seeded-planet/Study.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "seeded-replay/SameMaterial.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <array>
#include <bit>
#include <cstdio>
#include <limits>

namespace derivean::engine::test::planetChecks {
namespace {
bool sameBits(double first, double second) {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

bool sameVector(world::Vector3Double first, world::Vector3Double second) {
    return sameBits(first.coordinateX, second.coordinateX) && sameBits(first.coordinateY, second.coordinateY) &&
           sameBits(first.coordinateZ, second.coordinateZ);
}

void compareMotion(const simulation::motion::MotionReport& actual, const simulation::motion::MotionReport& expected) {
    require(actual.substeps == expected.substeps && actual.rejectedSubsteps == expected.rejectedSubsteps &&
                sameBits(actual.elapsedSeconds, expected.elapsedSeconds) &&
                sameBits(actual.shortestSubstepSeconds, expected.shortestSubstepSeconds) &&
                sameBits(actual.longestSubstepSeconds, expected.longestSubstepSeconds) &&
                sameBits(actual.maximumRelativeError, expected.maximumRelativeError),
            "motion coverage changed during replay");
    require(std::ranges::equal(
                actual.acceleration, expected.acceleration,
                [](const auto& first, const auto& second) {
                    return sameVector(first.pressureMetersPerSecondSquared, second.pressureMetersPerSecondSquared) &&
                           sameVector(first.gravityMetersPerSecondSquared, second.gravityMetersPerSecondSquared);
                }),
            "motion acceleration changed during replay");
    require(std::ranges::equal(actual.work, expected.work,
                               [](const auto& first, const auto& second) {
                                   return sameBits(first.pressureWorkJoules, second.pressureWorkJoules) &&
                                          sameBits(first.gravityWorkJoules, second.gravityWorkJoules) &&
                                          sameVector(first.pressureImpulseKilogramMetersPerSecond,
                                                     second.pressureImpulseKilogramMetersPerSecond) &&
                                          sameVector(first.gravityImpulseKilogramMetersPerSecond,
                                                     second.gravityImpulseKilogramMetersPerSecond) &&
                                          sameVector(first.gravityLoadImpulseKilogramMetersPerSecond,
                                                     second.gravityLoadImpulseKilogramMetersPerSecond);
                               }),
            "motion work or impulse changed during replay");
    const auto& first = actual.balance;
    const auto& second = expected.balance;
    require(
        sameBits(first.internalEnergyChangeJoules, second.internalEnergyChangeJoules) &&
            sameBits(first.kineticEnergyChangeJoules, second.kineticEnergyChangeJoules) &&
            sameBits(first.potentialEnergyChangeJoules, second.potentialEnergyChangeJoules) &&
            sameBits(first.energyResidualJoules, second.energyResidualJoules) &&
            sameBits(first.energyExchangeJoules, second.energyExchangeJoules) &&
            sameBits(first.energyAllowanceJoules, second.energyAllowanceJoules) &&
            sameVector(first.momentumResidualKilogramMetersPerSecond, second.momentumResidualKilogramMetersPerSecond) &&
            sameVector(first.angularMomentumResidualKilogramSquareMetersPerSecond,
                       second.angularMomentumResidualKilogramSquareMetersPerSecond) &&
            sameVector(first.centerOfMassResidualMeters, second.centerOfMassResidualMeters),
        "motion balance changed during replay");
}

initialPlanet::Balance inventory(const planetRun::Snapshot& snapshot) {
    const auto& fields = *snapshot.sample->matter->fields;
    require(snapshot.sample->time.step != 0 || std::ranges::all_of(fields.momentumKilogramMetersPerSecond,
                                                                   [](auto momentum) {
                                                                       return momentum == world::Vector3Double{};
                                                                   }),
            "planet changed momentum at rest");
    return seededStudy::totals(fields, snapshot.mechanics.potentialEnergyJoules);
}
} // namespace

planetRun::Snapshot seededReference(Configuration configuration) {
    // Independent S08 entry point and scheduling, on the very same grid (docs/seeded-graph.md).
    seededPlanet::Store store;
    WorkQueue queue{1};
    const auto refinement = configuration.surfaceRefinements;
    auto initial = seededPlanet::initializePlanet(store, {}, queue, configuration.stepCount, {}, 4, refinement, 0,
                                                  std::ldexp(1. / 3, -static_cast<int>(refinement)),
                                                  {configuration.seed, configuration.mixingAmplitude});
    if (!initial) {
        throw std::runtime_error(initial.error().reason);
    }
    require(initial->sample == store.read(), "S08 reference failed to publish");
    checkTime(initial->sample->time, 0, configuration.stepCount);
    const auto reference = checked(world::measureSurfaceReference(initial->sample->matter));
    const auto& matter = initial->sample->matter;
    auto instant = simulation::motion::advanceMotion(matter, matter->fields->revision, 0);
    require(instant && instant->matter == matter, "instant evaluation changed the independent S08 source");
    checkInitialMaterial(*matter->fields, initial->material, instant->material);
    return {0,
            std::move(initial->sample),
            std::move(instant->material),
            std::move(initial->mechanics),
            std::move(initial->layerByPoint),
            reference,
            initial->version,
            std::nullopt,
            std::make_shared<const simulation::motion::MotionReport>(std::move(instant->report))};
}

void compareInventory(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& reference, unsigned refinements,
                      std::uint64_t revision) {
    const auto& current = *snapshot.sample->matter;
    const auto& original = *reference.sample->matter;
    const auto count = original.fields->extents.size();
    require(snapshot.initialPointCount == std::array<std::size_t, 3>{200, 800, 3200}.at(refinements) &&
                reference.initialPointCount == snapshot.initialPointCount,
            "planet changed its initial S08 point count");
    require(snapshot.version == reference.version && snapshot.version == simulation::initialMixing::algorithmVersion,
            "planet changed the S08 mixing algorithm version");
    require(snapshot.material.belongsTo(current.fields) && current.fields->extents.size() == count &&
                snapshot.material.size() == count && snapshot.layerByPoint.size() == count &&
                snapshot.mechanics.volumes.size() == count && snapshot.mechanics.field &&
                snapshot.mechanics.field->fields == current.fields &&
                snapshot.mechanics.field->massesKilograms.size() == count &&
                snapshot.reference.fields == current.fields,
            std::format("expected {} complete S01/S04/S05 points for refinement {}", count, refinements));
    require(current.layout.coverage.lowerMeters == original.layout.coverage.lowerMeters &&
                current.layout.coverage.upperMeters == original.layout.coverage.upperMeters &&
                current.layout.cellWidthMeters == original.layout.cellWidthMeters &&
                current.layout.maximumReferences == original.layout.maximumReferences &&
                current.entries == original.entries &&
                snapshot.sample->continuation == reference.sample->continuation &&
                snapshot.layerByPoint == reference.layerByPoint &&
                snapshot.reference.radiusMeters == reference.reference.radiusMeters &&
                snapshot.reference.centerOfMassMeters == reference.reference.centerOfMassMeters,
            std::format("revision {} changed the index, continuation, shell map or surface reference", revision));
    require(original.fields->revision == revision, "unrelated reference revision");
    require(snapshot.hasBoundMotion() && reference.hasBoundMotion(), "missing or unrelated replay motion");
    compareMotion(*snapshot.motion, *reference.motion);
    compareMatter(*current.fields, *original.fields);
    require(std::ranges::equal(current.fields->fieldGradientRanges, original.fields->fieldGradientRanges,
                               [](auto first, auto second) {
                                   return first.point == second.point && first.offset == second.offset &&
                                          first.count == second.count;
                               }) &&
                std::ranges::equal(current.fields->fieldGradients, original.fields->fieldGradients,
                                   [](auto first, auto second) {
                                       return first.quantity == second.quantity &&
                                              first.component == second.component &&
                                              sameVector(first.derivativePerMeter, second.derivativePerMeter);
                                   }),
            "affine gradients changed during replay");
    seededStudy::compareMechanics(snapshot.mechanics, reference.mechanics);
    for (std::size_t point = 0; point < count; ++point) {
        require(seededReplay::sameMaterial(snapshot.material.at(point), reference.material.at(point)),
                std::format("revision {} changed S04 state at point {}", revision, point));
    }
    const auto balance = inventory(snapshot);
    const auto baseline = inventory(reference);
    compare(balance.ironMassKilograms, baseline.ironMassKilograms, "Fe kg");
    compare(balance.silicateMassKilograms, baseline.silicateMassKilograms, "Mg2SiO4 kg");
    compare(balance.internalEnergyJoules, baseline.internalEnergyJoules, "internal J");
    compare(balance.gravitationalEnergyJoules, baseline.gravitationalEnergyJoules, "gravity J");
}

void checkForeignColumns(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& foreign,
                         const planetRun::Snapshot& successor) {
    const auto& original = *snapshot.sample;
    const auto& other = *foreign.sample;
    require(original.time == other.time && original.matter->fields->revision == other.matter->fields->revision &&
                original.matter->fields->components != other.matter->fields->components &&
                original.matter->fields->internalEnergyJoules != other.matter->fields->internalEnergyJoules,
            "cross-run control needs distinct seeds on the same boundary");
    checkMotionDiagnostics(snapshot);
    const auto prepared = simulation::time::prepareDeepTimeSample(original.time).value();
    WorkQueue queue{2};
    const auto rejectMixed = [&](std::string_view column, auto replace) {
        auto mixed = snapshot;
        replace(mixed);
        const auto candidate = planetRun::PlanetModel::advance(mixed, prepared, queue);
        require(!candidate && !candidate.error().empty(),
                std::format("step {} accepted foreign {}", original.time.step, column));
        const planetView::Source source{mixed};
        require(!planetView::project(source, {}, 1), std::format("projection accepted foreign {}", column));
    };
    rejectMixed("S10 motion", [&](auto& mixed) {
        mixed.motion = foreign.motion;
        require(!mixed.hasBoundMotion(), "same-sized foreign report retained the source binding");
    });
    rejectMixed("S05 gravity", [&](auto& mixed) {
        mixed.mechanics = foreign.mechanics;
    });
    rejectMixed("S04 material", [&](auto& mixed) {
        mixed.material = foreign.material;
    });
    const auto rejectState = [&](std::string_view column, auto replace) {
        planetRun::MaterialColumn::States altered(snapshot.material.begin(), snapshot.material.end());
        replace(altered.back());
        const planetView::Source source{original.matter, altered, snapshot.mechanics, snapshot.reference};
        require(!planetView::project(source, {}, 1), std::format("projection accepted foreign {}", column));
        try {
            const planetRun::MaterialColumn invalid{original.matter->fields, std::move(altered)};
        } catch (const std::invalid_argument&) {
            return;
        }
        throw std::runtime_error(std::format("bound foreign {} to the original S01 fields", column));
    };
    rejectState("S04 energy", [&](auto& state) {
        state.internalEnergyJoules = other.matter->fields->internalEnergyJoules.back();
    });
    rejectState("S04 phases", [&](auto& state) {
        state.components = foreign.material.back().components;
    });
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::max()}) {
        rejectState("S04 component energy", [&](auto& state) {
            state.components.front().specificInternalEnergyJoulesPerKilogram = invalid;
        });
    }
    const auto valid = checked(planetRun::PlanetModel::advance(snapshot, prepared, queue));
    require(valid->sample->time == prepared.after && valid->runIdentity == snapshot.runIdentity,
            "valid retry lost the original run or clock");
    compareInventory(*valid, successor, 0, original.matter->fields->revision + 1);
}

void printInventory(const planetRun::Snapshot& snapshot, Configuration configuration) {
    const auto balance = inventory(snapshot);
    const simulation::initialPlanet::Parameters scenario;
    // Same rounding budget as the S08 independent 100-digit inventory (docs/seeded-checks.md).
    const auto mass = [&](double actual, double fraction, std::string_view label) {
        const double expected = scenario.massKilograms * fraction;
        compare(actual, expected, label, 16 * seededStudy::epsilon * expected);
    };
    mass(balance.ironMassKilograms, scenario.ironMassFraction, "Fe kg");
    mass(balance.silicateMassKilograms, scenario.silicateMassFraction, "Mg2SiO4 kg");
    const auto& time = snapshot.sample->time;
    const auto center = snapshot.reference.centerOfMassMeters;
    const auto motion = checked(simulation::motion::integrateMotion(*snapshot.sample->matter->fields));
    const auto line = std::format(
        "S09 | seed {} refinement {} | {} points | {}/{} at {} years | Fe {} kg, Mg2SiO4 {} kg, "
        "internal {} J, gravity {} J, kinetic {} J, center ({},{},{}) m, radius {} m",
        configuration.seed, configuration.surfaceRefinements, snapshot.material.size(), time.step, time.stepCount,
        planetRun::ageYears(time).str(), balance.ironMassKilograms, balance.silicateMassKilograms,
        balance.internalEnergyJoules, balance.gravitationalEnergyJoules, motion.kineticEnergyJoules, center.coordinateX,
        center.coordinateY, center.coordinateZ, snapshot.reference.radiusMeters);
    std::puts(line.c_str());
    std::fflush(stdout);
}
} // namespace derivean::engine::test::planetChecks
