#include "SimulationTestSupport.hpp"
#include "hydrostatic-thermal/ThermalInput.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace hydrostaticReference {
namespace {
using hydrostatic::RadialFailure;
using thermodynamics::ThermodynamicFailure;

void checkInvalidProfile(int& failures, const char* description, const auto& change) {
    auto input = thermalInput(Profile::layered, 4);
    change(input);
    const auto result = hydrostatic::initializeRadial(std::move(input));
    requireSimulationCondition(
        failures, !result && result.error().failure == RadialFailure::invalidInput && !result.error().reason.empty(),
        description);
}

void checkMaterialFailure(int& failures, hydrostatic::RadialInput input, ThermodynamicFailure expected,
                          double firstFraction, double lastFraction, const char* description) {
    const auto result = hydrostatic::solveRadial(input);
    if (result) {
        requireSimulationCondition(failures, false, description);
        return;
    }
    const auto& error = result.error();
    requireSimulationCondition(
        failures,
        error.failure == RadialFailure::materialFailure && error.materialError &&
            error.materialError->failure == expected && !error.reason.empty() && error.pressurePascals > 0 &&
            error.temperatureKelvin == input.layers.back().temperatureKelvin,
        std::format("{} | {} Pa, {} K, {}", description, error.pressurePascals, error.temperatureKelvin, error.reason)
            .c_str());
    requireSimulationNear(failures, description, error.innerMassFraction, firstFraction, 1.e-14, "mass fraction");
    requireSimulationNear(failures, description, error.outerMassFraction, lastFraction, 1.e-14, "mass fraction");
}

void checkFailedIteration(int& failures) {
    auto input = thermalInput(Profile::liquidIron, 4);
    input.maximumIterations = 1;
    auto iteration = hydrostatic::initializeRadial(input);
    if (!iteration) {
        throw std::runtime_error(iteration.error().reason);
    }
    const auto first = hydrostatic::iterateRadial(*iteration);
    const auto second = hydrostatic::iterateRadial(*iteration);
    const auto rejected = hydrostatic::solveRadial(input);
    requireSimulationCondition(
        failures,
        !first && !second && !rejected && !iteration->converged &&
            first.error().failure == RadialFailure::iterationLimit && second.error().failure == first.error().failure &&
            rejected.error().failure == first.error().failure && iteration->solution.diagnostics.iterations == 1,
        "4 GPa estimate, liquid Fe, four shells, one iteration must remain rejected on retry");
    if (!rejected) {
        const auto& error = rejected.error();
        requireSimulationCondition(
            failures,
            error.innerMassFraction < error.outerMassFraction && error.pressurePascals > 0 &&
                error.temperatureKelvin == 2400 &&
                error.diagnostics.maximumRelativeBalanceError > input.relativeTolerance &&
                error.diagnostics.maximumRelativePressureError > input.relativeTolerance &&
                error.diagnostics.surfacePressurePascals == 0 &&
                error.diagnostics.relativeMassError <= input.relativeTolerance,
            std::format("Failed equilibrium at q=[{},{}], {} Pa, {} K, relative balance {}, pressure {} vs {}",
                        error.innerMassFraction, error.outerMassFraction, error.pressurePascals,
                        error.temperatureKelvin, error.diagnostics.maximumRelativeBalanceError,
                        error.diagnostics.maximumRelativePressureError, input.relativeTolerance)
                .c_str());
    }
}

void checkMeltingBandConvergence(int& failures) {
    auto input = thermalInput(Profile::solidIron, 1);
    const auto initial = hydrostatic::initializeRadial(input);
    if (!initial) {
        throw std::runtime_error(initial.error().reason);
    }
    const auto pressure = initial->solution.shells.at(0).pressurePascals;
    const auto range =
        thermodynamics::ironLaw().temperatureRange(pressure, thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!range || range->transitionTemperaturesKelvin.size() != 2) {
        throw std::runtime_error(std::format("Missing Fe melting band at {} Pa", pressure));
    }
    input.layers.front().temperatureKelvin =
        0.5 * (range->transitionTemperaturesKelvin.front() + range->transitionTemperaturesKelvin.back());
    const auto solved = hydrostatic::solveRadial(input);
    requireSimulationCondition(failures, solved.has_value(),
                               "Smooth melting band converges uniquely without phase ambiguity");
}
} // namespace
} // namespace hydrostaticReference

int runHydrostaticRejectionTests() {
    using namespace hydrostaticReference;
    int failures = 0;
    checkInvalidProfile(failures, "Same total, Fe 6.4e21 and Mg2SiO4 3.6e21 kg disagree with the profile",
                        [](auto& input) {
                            input.inventory[0].kilograms = 6.4e21;
                            input.inventory[1].kilograms = 3.6e21;
                        });
    checkInvalidProfile(failures, "Negative Fe inventory", [](auto& input) {
        input.inventory[0].kilograms = -1;
    });
    checkInvalidProfile(failures, "Duplicate component", [](auto& input) {
        input.inventory.push_back(input.inventory[0]);
    });
    checkInvalidProfile(failures, "Fe plus Mg2SiO4 exceeds unity", [](auto& input) {
        input.layers.back().components[0].massFraction = 0.4;
    });
    checkInvalidProfile(failures, "Profile ends at q=0.9", [](auto& input) {
        input.layers.back().outerMassFraction = 0.9;
    });
    checkInvalidProfile(failures, "Reversed layer", [](auto& input) {
        input.layers.front().outerMassFraction = 1;
    });
    checkInvalidProfile(failures, "No shells in outer layer", [](auto& input) {
        input.layers.back().shellCount = 0;
    });
    checkInvalidProfile(failures, "Nonfinite temperature", [](auto& input) {
        input.layers.front().temperatureKelvin = std::numeric_limits<double>::quiet_NaN();
    });
    checkInvalidProfile(failures, "No initial pressure", [](auto& input) {
        input.initialCentralPressurePascals = 0;
    });
    checkInvalidProfile(failures, "Liquid mass fraction exceeds unity", [](auto& input) {
        input.layers.front().liquidMassFractions = {{thermodynamics::ironComponent, 1.01}};
    });
    auto unsupported = thermalInput(Profile::layered, 2);
    unsupported.layers.back().temperatureKelvin = 25000;
    checkMaterialFailure(failures, unsupported, thermodynamics::ThermodynamicFailure::unsupportedState, 0.5, 1,
                         "Outer mixture at 25000 K outside S04 after valid inner Fe");
    checkMeltingBandConvergence(failures);
    checkFailedIteration(failures);
    return failures;
}
} // namespace derivean::simulation::test
