#include "SimulationTestSupport.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/Measurements.hpp"
#include "initial-planet/Surface.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <chrono>

namespace derivean::simulation::test {
namespace initialControls {
namespace {
using hydrostatic::RadialSolution;
using initialPlanet::Parameters;

void checkRejectedInterior(int& failures, Parameters parameters, std::size_t count, bool center) {
    const auto inputs = describe(parameters, count);
    auto iteration = hydrostatic::initializeRadial(prepareControl(parameters, count));
    if (!iteration) {
        throw std::runtime_error(inputs + " | " + iteration.error().reason);
    }
    auto result = hydrostatic::iterateRadial(*iteration);
    while (result && !*result && iteration->solution.diagnostics.iterations < iteration->input.maximumIterations) {
        result = hydrostatic::iterateRadial(*iteration);
    }
    if (result) {
        throw std::runtime_error(std::format("{} | no material rejection, center at {} Pa", inputs,
                                             iteration->solution.centralPressurePascals));
    }
    const auto& error = result.error();
    const auto repeated = hydrostatic::iterateRadial(*iteration);
    const auto& first = iteration->solution.shells.front();
    const double limit = thermodynamics::forsteriteLaw().maximumPressurePascals;
    const double coordinate = center ? 0 : first.outerMassFraction / 2;
    const double pressure = center ? first.innerPressurePascals : first.pressurePascals;
    const double mass = parameters.massKilograms * first.outerMassFraction;
    requireSimulationCondition(
        failures,
        error.failure == hydrostatic::RadialFailure::materialFailure && error.materialError &&
            error.materialError->failure == thermodynamics::ThermodynamicFailure::unsupportedState &&
            std::ranges::contains(error.materialError->components, thermodynamics::forsteriteComponent) &&
            error.innerMassFraction == 0 && error.outerMassFraction == first.outerMassFraction &&
            error.pressurePascals == pressure && pressure > limit && std::isnan(error.temperatureKelvin) &&
            !iteration->converged && !repeated && repeated.error().reason == error.reason,
        std::format("{} | reject beyond {} Pa and retain failure on retry, sweep {} | {}", inputs, limit,
                    error.diagnostics.iterations, error.reason)
            .c_str());
    if (center) {
        requireSimulationCondition(failures, first.pressurePascals <= limit && first.outerPressurePascals < limit,
                                   std::format("{} | first sample {} Pa must be covered before center rejection",
                                               inputs, first.pressurePascals)
                                       .c_str());
    }
    if (currentTest.verbose) {
        std::printf("[rejected] %s | q=%.12g p=%.12g Pa first shell %.12g kg, temperature unavailable\n",
                    inputs.c_str(), coordinate, pressure, mass);
        if (first.innerPressurePascals > limit && first.outerPressurePascals < limit) {
            // At a midpoint rejection the face pressures come from the preceding complete sweep.
            // In the first constant-density shell the pressure drop is proportional to squared radius.
            const double dropFraction =
                (first.innerPressurePascals - limit) / (first.innerPressurePascals - first.outerPressurePascals);
            std::printf("[uncovered] pressure exceeds %.12g Pa through %.12g kg in the rejected discretization\n",
                        limit, mass * std::pow(dropFraction, 1.5));
        }
    }
}

RadialSolution solve(const hydrostatic::RadialInput& input, const std::string& inputs) {
    auto result = hydrostatic::solveRadial(input);
    if (!result) {
        throw std::runtime_error(std::format("{} | sweep {} at q=[{},{}] {} Pa | {}", inputs,
                                             result.error().diagnostics.iterations, result.error().innerMassFraction,
                                             result.error().outerMassFraction, result.error().pressurePascals,
                                             result.error().reason));
    }
    return std::move(*result);
}

void checkReplay(int& failures, Parameters parameters, const RadialSolution& solution) {
    const auto inputs = describe(parameters, solution.shells.size());
    const auto replay = solve(prepareControl(parameters, solution.shells.size()), inputs);
    const bool match = std::ranges::equal(solution.shells, replay.shells, [](const auto& first, const auto& second) {
        return first.components == second.components && first.innerMassFraction == second.innerMassFraction &&
               first.outerMassFraction == second.outerMassFraction &&
               first.innerRadiusMeters == second.innerRadiusMeters &&
               first.outerRadiusMeters == second.outerRadiusMeters &&
               first.innerPressurePascals == second.innerPressurePascals &&
               first.outerPressurePascals == second.outerPressurePascals &&
               first.pressurePascals == second.pressurePascals && first.temperatureKelvin == second.temperatureKelvin &&
               first.volumeCubicMeters == second.volumeCubicMeters &&
               first.internalEnergyJoules == second.internalEnergyJoules;
    });
    requireSimulationCondition(
        failures,
        match && replay.diagnostics.iterations == solution.diagnostics.iterations &&
            replay.gravitationalEnergyJoules == solution.gravitationalEnergyJoules &&
            replay.internalEnergyJoules == solution.internalEnergyJoules,
        (inputs + " identical shell inventories, geometry, energy and thermodynamic profile on replay").c_str());
}

std::pair<RadialSolution, Measurements> measure(int& failures, Parameters parameters, std::size_t count) {
    const auto inputs = describe(parameters, count);
    const auto start = std::chrono::steady_clock::now();
    const auto input = prepareControl(parameters, count);
    auto solution = solve(input, inputs);
    const double elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto& diagnostics = solution.diagnostics;
    if (solution.shells.empty()) {
        throw std::runtime_error(inputs + " | no solved shells");
    }
    requireSimulationCondition(failures,
                               solution.shells.size() == count && diagnostics.maximumRelativeBalanceError <= 1.e-12 &&
                                   diagnostics.maximumRelativePressureError <= 1.e-12 &&
                                   diagnostics.surfacePressurePascals == 0,
                               std::format("{} | {} shells, balance {}, pressure {} vs 1e-12 and free face {} Pa",
                                           inputs, solution.shells.size(), diagnostics.maximumRelativeBalanceError,
                                           diagnostics.maximumRelativePressureError, diagnostics.surfacePressurePascals)
                                   .c_str());
    const double entropy = input.layers.at(0).specificEntropyJoulesPerKilogramKelvin.value();
    const auto totals = inspectShells(failures, inputs, parameters, entropy, solution);
    const double mass = parameters.massKilograms;
    requireSimulationNear(failures, inputs.c_str(), solution.massKilograms, mass, 1.e-15 * mass, "kg");
    requireSimulationNear(failures, inputs.c_str(), totals.ironKilograms, parameters.ironMassFraction * mass,
                          1.e-15 * mass, "kg Fe");
    requireSimulationNear(failures, inputs.c_str(), totals.silicateKilograms, parameters.silicateMassFraction * mass,
                          1.e-15 * mass, "kg Mg2SiO4");
    requireSimulationNear(failures, inputs.c_str(), totals.volumeCubicMeters, solution.volumeCubicMeters,
                          1.e-14 * totals.volumeCubicMeters, "m^3");
    requireSimulationNear(failures, inputs.c_str(), totals.internalEnergyJoules, solution.internalEnergyJoules,
                          1.e-14 * std::abs(totals.internalEnergyJoules), "J");
    const double radius = std::cbrt(3 * totals.volumeCubicMeters / (4 * std::numbers::pi));
    requireSimulationNear(failures, inputs.c_str(), solution.radiusMeters, radius, 1.e-14 * radius, "m");
    checkSurface(failures, inputs, input, solution);
    if (currentTest.verbose) {
        std::printf(
            "[body] %s | sweeps=%zu elapsed=%.6g s s0=%.15g maxError=%.9g J/(kg K) V=%.12g m^3 R=%.12g m pc=%.12g Pa "
            "U=%.12g J gravity=%.12g J Fe=%.12g kg Mg2SiO4=%.12g kg FeLiquid=%.12g kg silicateLiquid=%.12g kg\n",
            inputs.c_str(), diagnostics.iterations, elapsedSeconds, entropy,
            totals.maximumEntropyErrorJoulesPerKilogramKelvin, totals.volumeCubicMeters, radius,
            solution.centralPressurePascals, totals.internalEnergyJoules, solution.gravitationalEnergyJoules,
            totals.ironKilograms, totals.silicateKilograms, totals.liquidIronKilograms, totals.liquidSilicateKilograms);
    }
    return {std::move(solution), totals};
}

void compareVariants(int& failures, Parameters baseline, std::size_t count) {
    const auto [reference, composition, warmer, lighter] = variants(baseline);
    const auto [body, totals] = measure(failures, reference, count);
    checkReplay(failures, reference, body);
    const auto [metalBody, metal] = measure(failures, composition, count);
    const auto [warmBody, warm] = measure(failures, warmer, count);
    const auto [lightBody, light] = measure(failures, lighter, count);
    const auto inputs = describe(reference, count);
    const double transfer = 0.01 * reference.massKilograms;
    requireSimulationNear(failures, inputs.c_str(), metal.ironKilograms - totals.ironKilograms, transfer,
                          2.e-15 * reference.massKilograms, "kg Fe transferred");
    requireSimulationNear(failures, inputs.c_str(), metal.silicateKilograms - totals.silicateKilograms, -transfer,
                          2.e-15 * reference.massKilograms, "kg Mg2SiO4 transferred");
    const auto compare = [&](Parameters changed, const RadialSolution& other, const Measurements& amounts) {
        const double volume = amounts.volumeCubicMeters - totals.volumeCubicMeters;
        const double radius = other.radiusMeters - body.radiusMeters;
        const double pressure = other.centralPressurePascals - body.centralPressurePascals;
        const double energy = amounts.internalEnergyJoules - totals.internalEnergyJoules;
        const double silicate = amounts.liquidSilicateKilograms / amounts.silicateKilograms -
                                totals.liquidSilicateKilograms / totals.silicateKilograms;
        const auto description =
            std::format("{} to {} | volume {} m^3 radius {} m pressure {} Pa energy {} J silicate liquid share {}",
                        inputs, describe(changed, count), volume, radius, pressure, energy, silicate);
        if (changed == warmer) {
            requireSimulationCondition(
                failures, volume > 0 && radius > 0 && pressure < 0 && energy > 0 && silicate > 0,
                (description + " | expected expansion, lower pressure, more internal energy and more melt").c_str());
        } else if (changed == composition) {
            requireSimulationCondition(
                failures, volume < 0 && radius < 0 && pressure > 0 && energy > 0,
                (description + " | expected contraction, higher pressure and more internal energy on the S04 reference")
                    .c_str());
        } else {
            requireSimulationCondition(
                failures, volume < 0 && radius < 0 && pressure < 0 && energy < 0,
                (description + " | expected smaller volume, radius, pressure and energy").c_str());
        }
    };
    compare(composition, metalBody, metal);
    compare(warmer, warmBody, warm);
    compare(lighter, lightBody, light);
}
} // namespace
} // namespace initialControls

int runInitialPlanetTests() {
    using namespace initialControls;
    int failures = 0;
    const auto [reference, composition, warmer, lighter] = variants(original);
    for (const auto count : {shellCount, 2 * shellCount, 4 * shellCount}) {
        for (const auto& parameters : {reference, composition, warmer}) {
            checkRejectedInterior(failures, parameters, count, false);
        }
    }
    // The requested -10% mass control is within S04. Keep its sensitivity separate from the rejected 1 M profile.
    compareVariants(failures, lighter, shellCount);
    compareVariants(failures, lighter, 2 * shellCount);
    const auto refined = variants(lighter);
    measure(failures, lighter, 4 * shellCount);
    checkRejectedInterior(failures, refined[1], 4 * shellCount, true);
    measure(failures, refined[2], 4 * shellCount);
    measure(failures, refined[3], 4 * shellCount);
    return failures;
}
} // namespace derivean::simulation::test
