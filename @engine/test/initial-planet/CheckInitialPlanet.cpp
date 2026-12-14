#include "CheckInitialPlanet.hpp"
#include "InspectPoints.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include <charconv>
#include <chrono>
#include <cstdio>
#include <limits>

namespace derivean::engine::test {
namespace {
using initialPlanet::Initialization;
using initialPlanet::Store;
using simulation::initialPlanet::Parameters;
constexpr double epsilon = std::numeric_limits<double>::epsilon();

template <typename Number> Number readNumber(std::string_view text) {
    Number value{};
    const auto* end = text.data() + text.size();
    const auto [position, error] = std::from_chars(text.data(), end, value);
    require(!text.empty() && position == end && error == std::errc{}, std::format("Invalid number {}", text));
    return value;
}

Initialization measure(Store& store, WorkQueue& workers, Parameters parameters, std::size_t shellCount,
                       unsigned refinements, double forceLimit) {
    const auto base = store.read();
    const auto input = simulation::initialPlanet::prepare(parameters, shellCount);
    if (!input) {
        throw std::runtime_error(input.error().reason);
    }
    const auto& inventory = input->inventory;
    require(inventory.size() == 2, "S07 missing initial component");
    const double entropy = input->layers.at(0).specificEntropyJoulesPerKilogramKelvin.value();
    std::printf("S07 input | %.17g kg, Fe %.17g kg, Mg2SiO4 %.17g kg, %.12g K, %.12g J/(kg K), "
                "%zu shells, refinement %u, force limit %.12g\n",
                parameters.massKilograms, inventory.front().kilograms, inventory.back().kilograms,
                parameters.potentialTemperatureKelvin, entropy, shellCount, refinements, forceLimit);
    const auto started = std::chrono::steady_clock::now();
    auto result =
        initialPlanet::initializePlanet(store, base, workers, 1, parameters, shellCount, refinements, 0, forceLimit);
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
    require(result->parameters == parameters && sample && sample == store.read() &&
                sample->time == simulation::time::deepTimeBoundary(0, 1).value() &&
                sample->matter->fields->revision == (base ? base->matter->fields->revision + 1 : 1) &&
                planet.counts.acceptedIntervals == 1 && planet.counts.evaluations == radial.diagnostics.iterations &&
                radial.diagnostics.iterations <= input->maximumIterations && radial.shells.size() == shellCount &&
                diagnostics.maximumRelativeForceResidual <= forceLimit,
            "S07 publication, resolution or convergence mismatch");
    const auto count = sample->matter->fields->extents.size();
    compare(static_cast<double>(count), std::ldexp(20. * (3. * shellCount - 2.), 2 * static_cast<int>(refinements)),
            "S07 point count");
    std::printf("S07 published | %zu points, %zu sweeps, %.6f s, fields %zu bytes, index %zu bytes, "
                "radius %.12g m, central pressure %.12g Pa, force residual %.12g, maximum radius error %.12g\n",
                count, radial.diagnostics.iterations, elapsed.count(),
                world::materialStorageBytes(*sample->matter->fields), world::indexStorageBytes(*sample->matter),
                diagnostics.equivalentRadiusMeters, radial.centralPressurePascals,
                diagnostics.maximumRelativeForceResidual, diagnostics.maximumRelativeRadiusError);
    const auto& balance = result->balance;
    compare(balance.ironMassKilograms, inventory.front().kilograms, "Fe kg",
            16 * epsilon * inventory.front().kilograms);
    compare(balance.silicateMassKilograms, inventory.back().kilograms, "Mg2SiO4 kg",
            16 * epsilon * inventory.back().kilograms);
    compare(balance.ironMassKilograms + balance.silicateMassKilograms, parameters.massKilograms, "total kg",
            16 * epsilon * parameters.massKilograms);
    if (parameters == Parameters{5.97217e24, 0.30, 0.70, 2400}) {
        compare(balance.ironMassKilograms, 1.791651e24, "S07 table Fe kg", 16 * epsilon * 1.791651e24);
        compare(balance.silicateMassKilograms, 4.180519e24, "S07 table Mg2SiO4 kg", 16 * epsilon * 4.180519e24);
    }
    inspectPoints(*result, entropy);
    return std::move(*result);
}
} // namespace

bool checkInitialPlanet(std::span<char*> arguments) try {
    require(arguments.size() == 3 || arguments.size() == 4,
            "Expected --initial-reference <shells> <refinements> [mass ratio]");
    const std::string_view mode = arguments.front();
    require(mode == "--initial-reference", "Expected --initial-reference");
    const auto shells = readNumber<std::size_t>(arguments[1]);
    const auto refinements = readNumber<unsigned>(arguments[2]);
    require(shells >= 2 && refinements < 16, "Multiple shell study needs a resolvable S01 mesh");
    const auto limit = std::ldexp(1. / 3, -static_cast<int>(refinements));
    Parameters reference;
    if (arguments.size() == 4) {
        reference.massKilograms *= readNumber<double>(arguments[3]);
    }
    Store store;
    WorkQueue workers{1};
    measure(store, workers, reference, shells, refinements, limit);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S07 graph failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
