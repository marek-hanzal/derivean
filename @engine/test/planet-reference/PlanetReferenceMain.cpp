#include "Inventory.hpp"
#include "Projection.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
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

constexpr std::uint64_t measuredBoundary = 5;

void compareTime(const hydrostatic::Store::View& sample, std::uint64_t step) {
    const auto expected = simulation::time::deepTimeBoundary(step, rootIntervals);
    require(expected && sample->time == *expected && sample->matter->fields->revision == step + 1,
            "publication differs from the exact expected physical boundary");
}

using RunStatus = planetRun::RunStatus<planetRun::Snapshot>;

void advance(RunStatus& status, WorkQueue& workers, std::size_t initialCount, std::uint64_t step) {
    planetRun::PlanetModel model;
    const auto before = status.snapshot ? status.snapshot->sample->matter->fields->extents.size() : 0;
    const auto start = std::chrono::steady_clock::now();
    const auto processStart = std::clock();
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, {}, false));
    const auto wallSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto cpuSeconds = double(std::clock() - processStart) / CLOCKS_PER_SEC;
    const auto& snapshot = *status.snapshot;
    compareTime(snapshot.sample, step);
    const auto& fields = snapshot.sample->matter->fields;
    require(snapshot.initialPointCount == initialCount && snapshot.material.belongsTo(fields) &&
                snapshot.reference.fields == fields && snapshot.mechanics.field->fields == fields,
            "production graph returned a mismatched initial count or derived data from a different revision");
    std::println("boundary initial={} seed={} amplitude={} k={} revision={} before={} current={} elapsed-s={} "
                 "wall-s={:.9g} cpu-s={:.9g}",
                 initialCount, status.configuration.seed, status.configuration.mixingAmplitude, step, fields->revision,
                 before, fields->extents.size(), snapshot.sample->time.elapsedSeconds.str(), wallSeconds, cpuSeconds);
    std::fflush(stdout);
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
    compareTime(control.sample, 0);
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

    const auto initialCount = matter->fields->extents.size();
    const auto runSeed = [&](std::uint64_t seed, double amplitude) {
        RunStatus status{.runIdentity = seed,
                         .configuration = {.seed = seed,
                                           .surfaceRefinements = refinement,
                                           .stepCount = rootIntervals,
                                           .mixingAmplitude = amplitude},
                         .targetStep = measuredBoundary,
                         .phase = planetRun::Phase::running,
                         .error = {},
                         .snapshot = {}};
        advance(status, workers, initialCount, 0);
        const auto initial = status.snapshot;
        if (amplitude == 0) {
            compareMatter(*initial->sample->matter->fields, *matter->fields);
        }
        const auto read = [&](std::uint64_t step) {
            const auto& snapshot = *status.snapshot;
            const auto& committed = snapshot.sample->matter;
            std::println("measure initial={} seed={} amplitude={} k={}", initialCount, seed, amplitude, step);
            compareInventory(measureInventory(committed, snapshot.material, snapshot.mechanics), controlInventory);
            auto projection =
                compareProjection(matter, mechanics, *shells, committed, snapshot.material, snapshot.mechanics);
            auto field = measureField(snapshot.mechanics, *shells, sphere);
            describeDifferences(std::format("seed{}-zero-k{}", seed, step), projection, controlReading.projection,
                                field, controlReading.field);
            return Reading{std::move(projection), std::move(field)};
        };
        auto starting = read(0);
        for (std::uint64_t step = 1; step <= measuredBoundary; ++step) {
            advance(status, workers, initialCount, step);
        }
        auto ending = read(measuredBoundary);
        describeDifferences(std::format("seed{}-amplitude{}-k5-k0", seed, amplitude), ending.projection,
                            starting.projection, ending.field, starting.field);
        if (amplitude == 0) {
            auto finalMatter = *status.snapshot->sample->matter->fields;
            finalMatter.revision = initial->sample->matter->fields->revision;
            compareMatter(finalMatter, *initial->sample->matter->fields);
            compare(status.snapshot->mechanics.potentialEnergyJoules, mechanics.potentialEnergyJoules,
                    "zero-amplitude potential energy J");
        } else {
            require(status.snapshot->sample->matter->fields->extents.size() > initialCount,
                    "the live graph did not resolve any supported composition interface by k=5");
        }
        return ending;
    };
    (void)runSeed(42, 0);
    (void)runSeed(43, 0);
    const auto first = runSeed(42, simulation::initialMixing::Settings{42}.amplitude);
    const auto second = runSeed(43, simulation::initialMixing::Settings{43}.amplitude);
    describeDifferences("seed43-seed42-k5", first.projection, second.projection, first.field, second.field);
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
    std::fprintf(stderr, "Planet reference failed | %s\n", failure.what());
    return 1;
} catch (...) {
    std::fputs("Planet reference failed | unknown exception\n", stderr);
    return 1;
}
