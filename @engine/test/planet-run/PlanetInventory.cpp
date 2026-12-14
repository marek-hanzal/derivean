#include "PlanetInventory.hpp"
#include "RunExpectations.hpp"
#include "seeded-planet/Gravity.hpp"
#include "seeded-planet/Study.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "seeded-replay/SameMaterial.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <array>
#include <cstdio>

namespace derivean::engine::test::planetChecks {
namespace {
initialPlanet::Balance inventory(const planetRun::Snapshot& snapshot) {
    const auto& fields = *snapshot.sample->matter->fields;
    require(std::ranges::all_of(fields.momentumKilogramMetersPerSecond,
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
    auto initial =
        seededPlanet::initializePlanet(store, {}, queue, configuration.stepCount, {}, 4, refinement, 0,
                                       std::ldexp(1. / 3, -static_cast<int>(refinement)), {configuration.seed});
    if (!initial) {
        throw std::runtime_error(initial.error().reason);
    }
    require(initial->sample == store.read(), "S08 reference failed to publish");
    checkTime(initial->sample->time, 0, configuration.stepCount);
    const auto reference = checked(world::measureSurfaceReference(initial->sample->matter));
    return {0,
            std::move(initial->sample),
            std::move(initial->material),
            std::move(initial->mechanics),
            std::move(initial->layerByPoint),
            reference};
}

void compareInventory(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& reference, unsigned refinements,
                      std::uint64_t revision) {
    const auto& current = *snapshot.sample->matter;
    const auto& original = *reference.sample->matter;
    const auto count = std::array<std::size_t, 3>{200, 800, 3200}.at(refinements);
    require(current.fields->extents.size() == count && snapshot.material.size() == count &&
                snapshot.layerByPoint.size() == count && snapshot.mechanics.volumes.size() == count &&
                snapshot.mechanics.field && snapshot.mechanics.field->fields == current.fields &&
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
    auto expected = *original.fields;
    expected.revision = revision;
    compareMatter(*current.fields, expected);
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
    const auto line =
        std::format("S09 | seed {} refinement {} | {} points | {}/{} at {} years | Fe {} kg, Mg2SiO4 {} kg, "
                    "internal {} J, gravity {} J, momentum (0,0,0) kg m/s, center ({},{},{}) m, radius {} m",
                    configuration.seed, configuration.surfaceRefinements, snapshot.material.size(), time.step,
                    time.stepCount, planetRun::ageYears(time).str(), balance.ironMassKilograms,
                    balance.silicateMassKilograms, balance.internalEnergyJoules, balance.gravitationalEnergyJoules,
                    center.coordinateX, center.coordinateY, center.coordinateZ, snapshot.reference.radiusMeters);
    std::puts(line.c_str());
    std::fflush(stdout);
}
} // namespace derivean::engine::test::planetChecks
