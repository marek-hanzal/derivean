#include "CornerComparison.hpp"
#include "Evolution.hpp"
#include "Projection.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <chrono>
#include <cstdio>
#include <ctime>
#include <optional>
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

void compareTime(const hydrostatic::Store::View& sample, std::uint64_t step, std::uint64_t rootIntervals) {
    const auto expected = simulation::time::deepTimeBoundary(step, rootIntervals);
    require(expected && sample->time == *expected && sample->matter->fields->revision == step + 1,
            "publication differs from the exact expected physical boundary");
}

using RunStatus = planetRun::RunStatus<planetRun::Snapshot>;

// A retry in S03 may report the last exhausted subdivision. Probe the same accepted input directly
// with no adaptation to distinguish that diagnosis from a material domain failure.
void diagnoseRejectedBoundary(const planetRun::Snapshot& snapshot, std::uint64_t stepSeconds, std::uint64_t step) {
    const auto& matter = snapshot.sample->matter;
    const auto duration = static_cast<double>(stepSeconds);
    const auto outcome = simulation::motion::advanceMotion(matter, matter->fields->revision + 1, duration);
    if (!outcome) {
        const auto& error = outcome.error();
        std::println("direct-rejection elapsed-s={:.14g} owner={} reason={}",
                     duration * static_cast<double>(step - 1) + error.elapsedSeconds,
                     error.point ? std::to_string(*error.point) : "body", error.reason);
    } else {
        std::println("direct-accepted duration-s={} substeps={}", duration, outcome->report.substeps);
    }
    std::fflush(stdout);
}

void advance(RunStatus& status, WorkQueue& workers, std::size_t initialCount, std::uint64_t step,
             bool diagnose = false) {
    planetRun::PlanetModel model;
    const auto before = status.snapshot ? status.snapshot->sample->matter->fields->extents.size() : 0;
    const auto start = std::chrono::steady_clock::now();
    const auto processStart = std::clock();
    auto next = planetRun::computeBoundary(model, workers, status, {}, {}, false);
    if (!next && diagnose && status.snapshot) {
        diagnoseRejectedBoundary(*status.snapshot, deepTimeSeconds / status.configuration.stepCount, step);
    }
    status.snapshot = checked(std::move(next));
    const auto wallSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto cpuSeconds = double(std::clock() - processStart) / CLOCKS_PER_SEC;
    const auto& snapshot = *status.snapshot;
    compareTime(snapshot.sample, step, status.configuration.stepCount);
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

void runResolution(unsigned refinement, const spherical::Profile& sphere, WorkQueue& workers, std::uint64_t stepSeconds,
                   std::string_view selection) {
    const auto rootIntervals = deepTimeSeconds / stepSeconds;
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
    compareTime(control.sample, 0, rootIntervals);
    const auto& matter = control.sample->matter;
    const auto& mechanics = control.balance.mechanics;
    auto shells = simulation::hydrostatic::balance::measureShells(*mechanics.field, control.layerByPoint);
    if (!shells) {
        throw std::runtime_error(shells.error().reason);
    }
    require(matter->fields->extents.size() == (200U << (2 * refinement)), "unexpected S06/S07 initial volume count");
    describeGeometry(control.radial, *shells, sphere);
    const auto controlInventory = measureInventory(matter, control.material, mechanics);
    const auto rest = simulation::motion::advanceMotion(matter, matter->fields->revision, 0);
    if (!rest) {
        throw std::runtime_error(rest.error().reason);
    }
    const Reading controlReading{
        compareProjection(matter, mechanics, *shells, matter, control.material, rest->report),
        measureField(mechanics, *shells, sphere),
    };

    const auto initialCount = matter->fields->extents.size();
    const std::uint64_t measuredBoundary = selection == "pair" ? 6 : 5;
    CornerComparison comparison;
    std::optional<Reading> unmixed;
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
        const auto& committed = initial->sample->matter;
        const auto inventory = measureInventory(committed, initial->material, initial->mechanics);
        compareInventory(inventory, controlInventory);
        require(initial->motion != nullptr, "missing initial motion column");
        const auto projection =
            compareProjection(matter, mechanics, *shells, committed, initial->material, *initial->motion);
        const auto field = measureField(initial->mechanics, *shells, sphere);
        if (!unmixed) {
            describeDifferences(std::format("seed{}-amplitude{}-S07-k0", seed, amplitude), projection,
                                controlReading.projection, field, controlReading.field);
            if (amplitude == 0) {
                unmixed = Reading{projection, field};
            }
        } else {
            const auto pair = std::format("seed{}-amplitude{}-zero-k0", seed, amplitude);
            describeDifferences(pair, projection, unmixed.value().projection, field, unmixed.value().field);
        }
        const auto probe = checked(world::readPosition(committed, {-959691, -366569, 0}));
        require(probe.material.has_value(), "central probe outside matter");
        const auto owner = probe.material->point;
        double energyAllowanceJoules = 0;
        for (std::uint64_t step = 1; step <= measuredBoundary; ++step) {
            advance(status, workers, initialCount, step, selection != "all");
            const auto& motion = status.snapshot->motion;
            require(motion && motion->substeps > 0 && status.snapshot->lastInterval,
                    "missing accepted mechanics for this interval");
            compare(motion->elapsedSeconds, static_cast<double>(stepSeconds), "mechanical coverage s");
            compare(motion->balance.energyResidualJoules, 0, "interval energy residual J",
                    motion->balance.energyAllowanceJoules);
            energyAllowanceJoules += motion->balance.energyAllowanceJoules +
                                     status.snapshot->lastInterval->gravitationalRemapAllowanceJoules.value_or(0);
            if (selection == "pair") {
                compareCorners(comparison, committed, status.snapshot->sample->matter, amplitude, step);
            }
            const auto& current = status.snapshot->sample->matter->fields;
            if (current->extents.size() == initialCount) {
                const double ratio = materialVolumeCubicMeters(current->extents.at(owner)) /
                                     materialVolumeCubicMeters(committed->fields->extents.at(owner));
                std::println("central-owner={} volume-ratio={:.12g} pressure-Pa={:.13g}", owner, ratio,
                             status.snapshot->material.at(owner).pressurePascals);
            }
            std::println("step={} accepted={} rejected={} shortest-s={} longest-s={} residual-J={:.12g}", step,
                         motion->substeps, motion->rejectedSubsteps, motion->shortestSubstepSeconds,
                         motion->longestSubstepSeconds, motion->balance.energyResidualJoules);
        }
        return measureEvolution(*status.snapshot, projection, field, inventory, *shells, sphere, energyAllowanceJoules);
    };
    if (selection == "pair") {
        const auto zero = runSeed(42, 0);
        compareEvolution("42-zero", runSeed(42, simulation::initialMixing::Settings{42}.amplitude), zero, false);
        return;
    }
    if (selection != "all") {
        const unsigned seed = selection == "43" ? 43 : 42;
        runSeed(seed, selection == "zero" ? 0 : simulation::initialMixing::Settings{seed}.amplitude);
        return;
    }
    const auto zero = runSeed(42, 0);
    compareEvolution("zero43-zero42", runSeed(43, 0), zero, true);
    const auto first = runSeed(42, simulation::initialMixing::Settings{42}.amplitude);
    const auto second = runSeed(43, simulation::initialMixing::Settings{43}.amplitude);
    compareEvolution("42-zero", first, zero, false);
    compareEvolution("43-zero", second, zero, false);
    compareEvolution("43-42", second, first, false);
}
} // namespace

void run(std::string_view selected, std::string_view duration, std::string_view selection) {
    require(selection == "zero" || selection == "42" || selection == "43" || selection == "pair" || selection == "all",
            "choose zero, 42, 43, pair or all");
    require(duration == "10" || duration == "100", "choose 10 or 100 seconds per boundary");
    const std::uint64_t stepSeconds = duration == "10" ? 10 : 100;
    require(selected == "all" || selected == "200" || selected == "800" || selected == "3200",
            "choose 200 or 800 or 3200 or all");
    const auto sphere = convergedSphere();
    WorkQueue workers{2};
    const simulation::initialMixing::Settings settings{42};
    std::println("inputs mass-kg={:.17g} Fe={} Mg2SiO4={} potential-K={} free-surface-Pa=0 shells={} root-intervals={} "
                 "k=0 elapsed-s=0 workers=2 mixing-length-m={} mixing-version={}",
                 parameters.massKilograms, parameters.ironMassFraction, parameters.silicateMassFraction,
                 parameters.potentialTemperatureKelvin, shellCount, deepTimeSeconds / stepSeconds,
                 settings.lengthMeters, simulation::initialMixing::algorithmVersion);
    for (const auto refinement : {0U, 1U, 2U}) {
        if (selected == "all" || selected == std::to_string(200U << (2 * refinement))) {
            runResolution(refinement, sphere, workers, stepSeconds, selection);
        }
    }
}
} // namespace derivean::engine::test::planetReference

int main(int count, char** arguments) try {
    derivean::engine::test::require(
        count <= 4, "usage: derivean-planet-reference-tests [200|800|3200|all] [10|100] [zero|42|43|pair|all]");
    derivean::engine::test::planetReference::run(count >= 2 ? arguments[1] : "all", count >= 3 ? arguments[2] : "10",
                                                 count == 4 ? arguments[3] : "all");
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Planet reference failed | %s\n", failure.what());
    return 1;
} catch (...) {
    std::fputs("Planet reference failed | unknown exception\n", stderr);
    return 1;
}
