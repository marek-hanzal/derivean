#include "SimulationTestSupport.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/fn/VerifyCoverage.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <chrono>
#include <tuple>

namespace derivean::simulation::test {
namespace {
auto selectedFields(const hydrostatic::RadialSolution& solution) {
    const auto& diagnostics = solution.diagnostics;
    return std::tie(solution.massKilograms, solution.volumeCubicMeters, solution.radiusMeters,
                    solution.centralPressurePascals, solution.internalEnergyJoules, solution.gravitationalEnergyJoules,
                    diagnostics.iterations, diagnostics.relativeMassError,
                    diagnostics.maximumRelativeComponentMassError, diagnostics.surfacePressurePascals,
                    diagnostics.maximumRelativePressureError, diagnostics.maximumRelativeBalanceError);
}

auto shellFields(const hydrostatic::RadialShell& shell) {
    return std::tie(shell.innerMassFraction, shell.outerMassFraction, shell.innerRadiusMeters, shell.outerRadiusMeters,
                    shell.innerPressurePascals, shell.outerPressurePascals, shell.volumeCubicMeters, shell.components,
                    shell.internalEnergyJoules, shell.pressurePascals, shell.temperatureKelvin);
}

void checkCoverage(int& failures, initialPlanet::Parameters parameters, std::size_t count, bool expectCoverage) {
    const auto inputs = initialControls::describe(parameters, count);
    auto selected = hydrostatic::solveRadial(initialControls::prepareControl(parameters, count));
    if (!selected) {
        throw std::runtime_error(inputs +
                                 " | selected S06 solve failed before checking coverage: " + selected.error().reason);
    }
    const auto location = std::format("{} | selected center {} Pa", inputs, selected->centralPressurePascals);
    const auto limitingLaw =
        parameters.silicateMassFraction == 0 ? thermodynamics::ironLaw() : thermodynamics::forsteriteLaw();
    requireSimulationCondition(failures,
                               selected->shells.size() == count &&
                                   selected->centralPressurePascals <= limitingLaw.maximumPressurePascals,
                               (location + " selected grid converged inside material coverage").c_str());
    const auto before = *selected;
    const auto start = std::chrono::steady_clock::now();
    const auto result = initialPlanet::verifyCoverage(parameters, *selected);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (currentTest.verbose) {
        std::printf("[coverage] %s | %.9g s\n", location.c_str(), seconds);
    }
    requireSimulationCondition(
        failures,
        result.has_value() == expectCoverage &&
            (result || (result.error().contains("q=") && result.error().contains(" Pa") &&
                        result.error().contains(std::format("component {}", limitingLaw.component)))),
        std::format("{} | expected {}, got {}", location, expectCoverage ? "coverage" : "rejection",
                    result ? "coverage" : result.error())
            .c_str());
    // Diagnostic refinements can veto this grid. They must never supply its shell values, totals or residuals.
    requireSimulationCondition(failures,
                               selectedFields(*selected) == selectedFields(before) &&
                                   std::ranges::equal(selected->shells, before.shells, {}, shellFields, shellFields),
                               (location + " selected radial solution unchanged").c_str());
}
} // namespace

int runInitialCoverageTests() {
    using namespace initialControls;
    int failures = 0;
    const auto [reference, richer, warmer, lighter] = variants(original);
    // A cold iron body can alternate between adjacent representable central pressures under refinement.
    checkCoverage(failures, {159, 1, 0, 500}, 2, true);
    for (const auto& parameters : variants(initialPlanet::Parameters{})) {
        checkCoverage(failures, parameters, shellCount, true);
    }
    for (const auto& parameters : {reference, richer, warmer, lighter}) {
        checkCoverage(failures, parameters, shellCount, true);
    }
    // A body just below 1,000 GPa on 2 shells that crosses 1,000 GPa upon shell refinement must be vetoed.
    auto superEarth = reference;
    superEarth.massKilograms = 9.0 * reference.massKilograms;
    const auto coarse = hydrostatic::solveRadial(prepareControl(superEarth, 2));
    if (coarse && coarse->centralPressurePascals <= thermodynamics::forsteriteLaw().maximumPressurePascals) {
        checkCoverage(failures, superEarth, 2, false);
    }
    return failures;
}
} // namespace derivean::simulation::test
