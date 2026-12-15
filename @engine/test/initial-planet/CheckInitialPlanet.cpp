#include "CheckInitialPlanet.hpp"
#include "CheckColumn.hpp"
#include "InspectPoints.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-balance/fn/Balance.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "planet-run/schema/Configuration.hpp"
#include <charconv>
#include <chrono>
#include <cstdio>
#include <limits>

namespace derivean::engine::test {
namespace {
namespace controls = simulation::test::initialControls;
using initialPlanet::Initialization;
using initialPlanet::Store;
using simulation::initialPlanet::Parameters;
constexpr auto stepCount = planetRun::Configuration{}.stepCount;
constexpr double epsilon = std::numeric_limits<double>::epsilon();

template <typename Number> Number readNumber(std::string_view text) {
    Number value{};
    const auto [position, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    require(!text.empty() && position == text.data() + text.size() && error == std::errc{},
            std::format("Invalid number {}", text));
    return value;
}

Initialization measure(Store& store, WorkQueue& workers, Parameters parameters, std::size_t shellCount,
                       unsigned refinements, double forceLimit) {
    const auto base = store.read();
    const auto input = controls::prepareControl(parameters, shellCount);
    const auto& inventory = input.inventory;
    require(inventory.size() == 2, "S07 missing initial component");
    // Independent decimal products for the approved 0.85 Earth masses at 30/70 (docs/initial-graph.md).
    const auto checkDefault = [&](double ironKilograms, double silicateKilograms, std::string_view stage,
                                  double relativeTolerance) {
        if (parameters == Parameters{}) {
            constexpr double expectedIronKilograms = 1.52290335e24;
            constexpr double expectedSilicateKilograms = 3.55344115e24;
            compare(ironKilograms, expectedIronKilograms, std::format("S07 default {} Fe kg", stage),
                    relativeTolerance * expectedIronKilograms);
            compare(silicateKilograms, expectedSilicateKilograms, std::format("S07 default {} Mg2SiO4 kg", stage),
                    relativeTolerance * expectedSilicateKilograms);
        }
    };
    checkDefault(inventory.front().kilograms, inventory.back().kilograms, "input", 2 * epsilon);
    const double entropy = input.layers.at(0).specificEntropyJoulesPerKilogramKelvin.value();
    std::printf("S07 input | %.17g kg, Fe %.17g kg, Mg2SiO4 %.17g kg, %.12g K, %.12g J/(kg K), "
                "%zu shells, refinement %u, force limit %.12g\n",
                parameters.massKilograms, inventory.front().kilograms, inventory.back().kilograms,
                parameters.potentialTemperatureKelvin, entropy, shellCount, refinements, forceLimit);
    const auto started = std::chrono::steady_clock::now();
    auto result = initialPlanet::initializePlanet(store, base, workers, stepCount, parameters, shellCount, refinements,
                                                  0, forceLimit);
    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started);
    if (!result) {
        require(store.read() == base, "S07 published a rejected planet");
        throw std::runtime_error(
            std::format("after {:.6f} s with unchanged store: {}", elapsed.count(), result.error().reason));
    }

    const auto& planet = result->planet;
    const auto& radial = planet.radial;
    const auto& sample = planet.sample;
    const auto& diagnostics = planet.balance.diagnostics;
    const auto coverage = simulation::hydrostatic::solveRadial(input);
    if (!coverage) {
        throw std::runtime_error(coverage.error().reason);
    }
    const auto sweeps = coverage->diagnostics.iterations;
    require(result->parameters == parameters && sample && sample == store.read() &&
                sample->time == simulation::time::deepTimeBoundary(0, stepCount).value() &&
                sample->matter->fields->revision == (base ? base->matter->fields->revision + 1 : 1) &&
                planet.counts.acceptedIntervals == 1 && planet.counts.evaluations == sweeps &&
                planet.counts.repetitions + 1 == sweeps && radial.diagnostics.iterations > 0 &&
                radial.diagnostics.iterations <= input.maximumIterations && radial.shells.size() == shellCount &&
                diagnostics.maximumRelativeForceResidual <= forceLimit,
            "S07 publication, resolution or convergence mismatch");
    const auto count = sample->matter->fields->extents.size();
    compare(static_cast<double>(count), std::ldexp(20. * (3. * shellCount - 2.), 2 * static_cast<int>(refinements)),
            "S07 point count");
    std::printf(
        "S07 published | %zu points, %zu S06 sweeps, %zu S07 iterations, %.6f s, fields %zu bytes, index %zu bytes, "
        "radius %.12g m, central pressure %.12g Pa, force residual %.12g, maximum radius error %.12g\n",
        count, sweeps, radial.diagnostics.iterations, elapsed.count(),
        world::materialStorageBytes(*sample->matter->fields), world::indexStorageBytes(*sample->matter),
        diagnostics.equivalentRadiusMeters, radial.centralPressurePascals, diagnostics.maximumRelativeForceResidual,
        diagnostics.maximumRelativeRadiusError);
    const auto& balance = result->balance;
    compare(balance.ironMassKilograms, inventory.front().kilograms, "Fe kg",
            16 * epsilon * inventory.front().kilograms);
    compare(balance.silicateMassKilograms, inventory.back().kilograms, "Mg2SiO4 kg",
            16 * epsilon * inventory.back().kilograms);
    compare(balance.ironMassKilograms + balance.silicateMassKilograms, parameters.massKilograms, "total kg",
            16 * epsilon * parameters.massKilograms);
    const auto [ironKilograms, silicateKilograms] = inspectPoints(*result, entropy);
    checkDefault(ironKilograms, silicateKilograms, "committed points", 16 * epsilon);
    checkColumn(*result, refinements);
    return std::move(*result);
}

void checkVariants(Store& store, const Initialization& reference, std::size_t shells, unsigned refinements,
                   double limit) {
    WorkQueue workers{2};
    const auto [baseline, composition, warmer, lighter] = controls::variants(reference.parameters);
    const auto run = [&](Store& target, Parameters parameters) {
        return measure(target, workers, parameters, shells, refinements, limit);
    };
    {
        Store other;
        const auto replay = run(other, baseline);
        compareMatter(*replay.planet.sample->matter->fields, *reference.planet.sample->matter->fields);
        require(replay.balance == reference.balance && replay.planet.sample->time == reference.planet.sample->time &&
                    replay.planet.layerByPoint == reference.planet.layerByPoint &&
                    replay.planet.radial.diagnostics.iterations == reference.planet.radial.diagnostics.iterations,
                "S07 replay changed the initial balance, time, shell assignment or sweep count");
    }
    const auto& before = reference.balance;
    const double tolerance = 16 * epsilon * baseline.massKilograms;
    const auto after = run(store, composition).balance;
    const double change = 0.01 * baseline.massKilograms;
    compare(after.ironMassKilograms - before.ironMassKilograms, change, "change in Fe kg", tolerance);
    compare(before.silicateMassKilograms - after.silicateMassKilograms, change, "change in Mg2SiO4 kg", tolerance);
    const auto hot = run(store, warmer).balance;
    compare(hot.ironMassKilograms, before.ironMassKilograms, "hot Fe kg", tolerance);
    compare(hot.silicateMassKilograms, before.silicateMassKilograms, "hot Mg2SiO4 kg", tolerance);
    require(hot.internalEnergyJoules > before.internalEnergyJoules,
            "S07 warmer control did not increase internal energy");
    const auto small = run(store, lighter);
    compare(small.balance.ironMassKilograms, 0.9 * before.ironMassKilograms, "lighter Fe kg", tolerance);
    compare(small.balance.silicateMassKilograms, 0.9 * before.silicateMassKilograms, "lighter Mg2SiO4 kg", tolerance);
    require(small.planet.radial.centralPressurePascals < reference.planet.radial.centralPressurePascals,
            "S07 lighter control did not decrease central pressure");
    std::printf("S07 variants PASS | Fe +%.17g kg, Mg2SiO4 -%.17g kg within %.12g kg, "
                "hot internal energy change %.17g J\n",
                after.ironMassKilograms - before.ironMassKilograms,
                before.silicateMassKilograms - after.silicateMassKilograms, tolerance,
                hot.internalEnergyJoules - before.internalEnergyJoules);
}
} // namespace

bool checkInitialPlanet(std::span<char*> arguments) try {
    constexpr std::string_view usage =
        "Expected --initial-reference or --initial-planet <shells> <refinements> [mass ratio]";
    require(arguments.size() == 3 || arguments.size() == 4, usage);
    const std::string_view mode = arguments.front();
    require(mode == "--initial-reference" || mode == "--initial-planet", usage);
    const auto shells = readNumber<std::size_t>(arguments[1]);
    const auto refinements = readNumber<unsigned>(arguments[2]);
    require(shells >= 2 && refinements < 16, "Multiple shell study needs a resolvable S01 mesh");
    const auto limit = simulation::hydrostatic::coarseForceResidualLimit(refinements);
    Parameters reference;
    if (arguments.size() == 4) {
        reference = controls::original;
        reference.massKilograms *= readNumber<double>(arguments[3]);
    }
    Store store;
    WorkQueue workers{1};
    const auto initial = measure(store, workers, reference, shells, refinements, limit);
    if (mode == "--initial-planet") {
        checkVariants(store, initial, shells, refinements, limit);
    }
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S07 graph failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
