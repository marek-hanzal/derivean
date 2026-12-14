#include "Inventory.hpp"
#include "Projection.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include <chrono>
#include <cstdio>
#include <ctime>
#include <print>

namespace derivean::engine::test::planetReference {
namespace {
struct Reading {
    Projection projection;
    std::vector<Vector3Double> field;
};

template <class Initialize> auto timed(std::string_view label, Initialize&& initialize) {
    std::println("initialization begin {}", label);
    std::fflush(stdout);
    const auto start = std::chrono::steady_clock::now();
    const auto processStart = std::clock();
    auto result = initialize();
    std::println("initialization end {} wall-s={:.9g} cpu-s={:.9g}", label,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
                 double(std::clock() - processStart) / CLOCKS_PER_SEC);
    return result;
}

void compareTime(const hydrostatic::Store::View& sample) {
    const auto expected = simulation::time::deepTimeBoundary(0, rootIntervals);
    require(expected && sample->time == *expected, "initializer advanced the physical clock");
}

void runResolution(unsigned refinement, const spherical::Profile& sphere, WorkQueue& workers) {
    const auto label = [=](std::string_view stage, std::uint64_t seed, double amplitude) {
        return std::format("{} initial={} seed={} amplitude={}", stage, 200U << (2 * refinement), seed, amplitude);
    };
    const double limit = std::ldexp(1. / 3, -static_cast<int>(refinement));
    const auto control = timed(label("S06/S07", 0, 0), [&] {
        hydrostatic::Store store;
        auto initial = initialPlanet::initializePlanet(store, {}, workers, rootIntervals, parameters, shellCount,
                                                       refinement, 0, limit);
        if (!initial) {
            throw std::runtime_error(initial.error().reason);
        }
        require(initial->planet.sample == store.read(), "S06/S07 graph did not publish its result");
        return std::move(initial->planet);
    });
    compareTime(control.sample);
    const auto& matter = control.sample->matter;
    const auto& mechanics = control.balance.mechanics;
    auto shells = simulation::hydrostatic::balance::measureShells(*mechanics.field, control.layerByPoint);
    if (!shells) {
        throw std::runtime_error(shells.error().reason);
    }
    require(matter->fields->extents.size() == (200U << (2 * refinement)), "unexpected S06/S07 initial volume count");
    describeGeometry(control.radial, *shells, sphere);
    const auto controlInventory = measureInventory(matter, control.material, mechanics);
    const Reading controlReading{
        compareProjection(matter, mechanics, *shells, matter, control.material, mechanics),
        measureField(mechanics, *shells, sphere),
    };

    for (const auto seed : {42ULL, 43ULL}) {
        const auto zero = timed(label("S08 zero", seed, 0), [&] {
            seededPlanet::Store store;
            auto initial = seededPlanet::initializePlanet(store, {}, workers, rootIntervals, parameters, shellCount,
                                                          refinement, 0, limit, {.seed = seed, .amplitude = 0});
            if (!initial) {
                throw std::runtime_error(initial.error().reason);
            }
            require(initial->sample == store.read(), "S08 zero graph did not publish its result");
            return std::move(*initial);
        });
        compareTime(zero.sample);
        compareMatter(*zero.sample->matter->fields, *matter->fields);
        compare(zero.mechanics.potentialEnergyJoules, mechanics.potentialEnergyJoules, "S08 zero potential energy J");
        std::println("S08 zero matches committed S07 inventory, clock and binding energy exactly");
    }

    const auto seeded = [&](std::uint64_t seed) {
        const auto snapshot = timed(label("production graph", seed, 0.01), [&] {
            return checked(planetRun::PlanetModel::initialize(
                {.seed = seed, .surfaceRefinements = refinement, .stepCount = rootIntervals}, seed, {}, workers));
        });
        compareTime(snapshot->sample);
        const auto& committed = snapshot->sample->matter;
        require(snapshot->material.belongsTo(committed->fields) && snapshot->reference.fields == committed->fields,
                "production graph returned derived data from a different revision");
        const auto current = measureInventory(committed, snapshot->material, snapshot->mechanics);
        compareInventory(current, controlInventory);
        auto projection =
            compareProjection(matter, mechanics, *shells, committed, snapshot->material, snapshot->mechanics);
        auto field = measureField(snapshot->mechanics, *shells, sphere);
        describeDifferences(std::format("seed{}-zero", seed), projection, controlReading.projection, field,
                            controlReading.field);
        return Reading{std::move(projection), std::move(field)};
    };
    const auto first = seeded(42);
    const auto second = seeded(43);
    describeDifferences("seed43-seed42", first.projection, second.projection, first.field, second.field);
}
} // namespace

void run() {
    const auto sphere = convergedSphere();
    WorkQueue workers{4};
    const simulation::initialMixing::Settings settings{42};
    std::println("inputs mass-kg={:.17g} Fe={} Mg2SiO4={} potential-K={} free-surface-Pa=0 shells={} root-intervals={} "
                 "k=0 elapsed-s=0 workers=4 mixing-length-m={} mixing-version={}",
                 parameters.massKilograms, parameters.ironMassFraction, parameters.silicateMassFraction,
                 parameters.potentialTemperatureKelvin, shellCount, rootIntervals, settings.lengthMeters,
                 simulation::initialMixing::algorithmVersion);
    for (const auto refinement : {0U, 1U, 2U}) {
        runResolution(refinement, sphere, workers);
    }
}
} // namespace derivean::engine::test::planetReference

int main() try {
    derivean::engine::test::planetReference::run();
    return 0;
} catch (const std::exception& failure) {
    std::println(stderr, "Planet reference failed | {}", failure.what());
    return 1;
}
