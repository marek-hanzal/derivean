#include "isentropic/IsentropicTests.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "mixture/Checks.hpp"
#include <limits>

namespace derivean::simulation::test {
void checkIsentropicIronIntersections(int& failures);
void checkIsentropicCoverage(int& failures);
void checkEntropyResolution(int& failures);

namespace {
using namespace thermodynamics;
using enum ThermodynamicFailure;
constexpr double meltingPressurePascals = 100e6;
constexpr double meltingTemperatureKelvin = 1800;
constexpr double entropyJump = 400000.0 / meltingTemperatureKelvin;
constexpr world::ComponentMass pure[]{{19, 1}};
constexpr world::ComponentMass mixtureMasses[]{{25, 3}, {19, 1}};

// Extend only the test isobar of S04 with constant heat capacities on either side (docs/isentropic.md).
constexpr ComponentLaw melting{19,
                               meltingPressurePascals,
                               meltingPressurePascals,
                               -1e6,
                               [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
                                   return TemperatureRange{1200, 2400, {meltingTemperatureKelvin}};
                               },
                               [](double pressure, double temperature,
                                  EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
                                   const double energy = 1000 * (temperature - meltingTemperatureKelvin);
                                   const double entropy = 1000 * std::log(temperature / meltingTemperatureKelvin);
                                   const PhaseProperties solid{0, 300e-6, 0, energy, entropy};
                                   const PhaseProperties liquid{1, 0, 350e-6, energy + 400000 - pressure * 50e-6,
                                                                entropy + entropyJump};
                                   if (temperature == meltingTemperatureKelvin) {
                                       return ComponentEquilibrium{solid, liquid};
                                   }
                                   return ComponentEquilibrium{temperature < meltingTemperatureKelvin ? solid : liquid};
                               }};
constexpr ComponentLaw inert{
    25,
    meltingPressurePascals,
    meltingPressurePascals,
    -1e6,
    [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        return TemperatureRange{1500, 2100};
    },
    [](double, double temperature, EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        return ComponentEquilibrium{{0, 100e-6, 0, 800 * (temperature - meltingTemperatureKelvin) - 10000,
                                     800 * std::log(temperature / meltingTemperatureKelvin) - 100}};
    }};
constexpr ComponentLaw laws[]{inert, melting};

void checkQuarterMelt(int& failures) {
    constexpr auto inputs = "1 kg at 100 MPa, entropy 100000/1800 J/(kg K) above solid";
    const auto state = evaluateAtPressureAndEntropy(pure, laws, meltingPressurePascals, 100000.0 / 1800);
    if (!mixture::accepted(failures, state, inputs)) {
        return;
    }
    const auto& phases = state->components.at(0);
    requireSimulationNear(failures, inputs, state->temperatureKelvin, 1800, 1e-12, "K");
    requireSimulationNear(failures, inputs, phases.liquidMassKilograms, 0.25, 1e-14, "kg liquid");
    requireSimulationNear(failures, inputs, phases.solidMassKilograms, 0.75, 1e-14, "kg solid");
    requireSimulationNear(failures, inputs, state->volumeCubicMeters * 1e6, 312.5, 1e-12, "cm³");
    requireSimulationNear(failures, inputs, state->internalEnergyJoules, 98750, 1e-9, "J");
    const double expansionWorkJoules = state->pressurePascals * (state->volumeCubicMeters - 300e-6);
    requireSimulationNear(failures, inputs, expansionWorkJoules, 1250, 1e-9, "J expansion work");
    requireSimulationNear(failures, inputs, state->internalEnergyJoules + expansionWorkJoules, 100000, 1e-9,
                          "J enthalpy");
    mixture::rejected(failures, evaluateAtPressureAndTemperature(pure, laws, meltingPressurePascals, 1800),
                      ambiguousState, "No phase information at the same pressure and temperature");
}

void checkMixture(int& failures) {
    constexpr auto inputs = "1 kg melting plus 3 kg inert solid at 100 MPa";
    const double target = (100000.0 / 1800 - 300) / 4;
    const auto state = evaluateAtPressureAndEntropy(mixtureMasses, laws, meltingPressurePascals, target);
    if (mixture::accepted(failures, state, inputs)) {
        const auto& first = state->components.at(0);
        const auto& second = state->components.at(1);
        requireSimulationCondition(failures,
                                   first.component == 19 && second.component == 25 && second.solidMassKilograms == 3 &&
                                       second.liquidMassKilograms == 0,
                                   "Inert material stays solid in key order");
        requireSimulationNear(failures, inputs, first.liquidMassKilograms, 0.25, 1e-14, "kg liquid");
        requireSimulationNear(failures, inputs, state->volumeCubicMeters * 1e6, 612.5, 1e-12, "cm³");
        requireSimulationNear(failures, inputs, state->internalEnergyJoules, 68750, 1e-9, "J");
        requireSimulationNear(failures, inputs, state->specificEntropyJoulesPerKilogramKelvin, target, 1e-12,
                              "J/(kg K)");
    }
    // Closed isobaric solutions either side of the discontinuity, including both pure endpoints.
    for (double share : {0., 1.}) {
        for (double offsetKelvin : {0., 0.001, 150.}) {
            const double temperature = 1800 + (share == 0 ? -offsetKelvin : offsetKelvin);
            const double entropy = 850 * std::log(temperature / 1800) - 75 + share * 100000 / 1800;
            const auto result = evaluateAtPressureAndEntropy(mixtureMasses, laws, meltingPressurePascals, entropy);
            const auto details = std::format("{} at {} J/(kg K)", inputs, entropy);
            if (mixture::accepted(failures, result, details.c_str())) {
                requireSimulationNear(failures, details.c_str(), result->temperatureKelvin, temperature, 1e-10, "K");
                requireSimulationNear(failures, details.c_str(), result->components.at(0).liquidMassKilograms, share,
                                      1e-14, "kg liquid");
            }
        }
    }
}

void checkCoexistence(int& failures) {
    ComponentLaw transition = inert;
    transition.temperatureRange = [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        return TemperatureRange{1800, 1800, {1800}};
    };
    transition.evaluate = [](double, double,
                             EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        return ComponentEquilibrium{{0, 100e-6, 0, 0, 0}, PhaseProperties{0, 90e-6, 0, 91000, 50}};
    };
    const ComponentLaw coincident[]{melting, transition};
    constexpr world::ComponentMass solid[]{{25, 1}};
    const auto state = evaluateAtPressureAndEntropy(solid, coincident, meltingPressurePascals, 25);
    if (mixture::accepted(failures, state, "Half solid transition at 25 J/(kg K)")) {
        requireSimulationNear(failures, "Solid volume", state->volumeCubicMeters * 1e6, 95, 1e-12, "cm³");
        requireSimulationNear(failures, "Solid contraction", state->internalEnergyJoules, 45500, 1e-9, "J");
        requireSimulationCondition(failures, state->components.at(0).liquidMassKilograms == 0,
                                   "No melt between solids");
    }
    const auto ambiguous = evaluateAtPressureAndEntropy(mixtureMasses, coincident, meltingPressurePascals, 25);
    mixture::rejected(failures, ambiguous, ambiguousState, "Two simultaneous jumps with only one entropy constraint");
    requireSimulationCondition(failures,
                               !ambiguous && ambiguous.error().components == std::vector<std::uint32_t>{19, 25},
                               "Identify both free components");
    for (double endpoint : {0., 1.}) {
        const double entropy = endpoint * (entropyJump + 150) / 4;
        const auto unique = evaluateAtPressureAndEntropy(mixtureMasses, coincident, meltingPressurePascals, entropy);
        if (mixture::accepted(failures, unique, "An extreme fixes both endpoint shares")) {
            requireSimulationNear(failures, "Coincident limits", unique->volumeCubicMeters * 1e6, 600 + 20 * endpoint,
                                  1e-12, "cm³");
        }
    }
}

void checkRejections(int& failures) {
    constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    mixture::rejected(failures, evaluateAtPressureAndEntropy(pure, laws, meltingPressurePascals, missing), invalidInput,
                      "Nonfinite target entropy");
    mixture::rejected(failures, evaluateAtPressureAndEntropy(pure, laws, -1, 50), invalidInput, "Negative pressure");
    mixture::rejected(failures, evaluateAtPressureAndEntropy(pure, {}, meltingPressurePascals, 50), unknownComponent,
                      "Unknown positive mass");
    for (double outside : {-500., 600.}) {
        mixture::rejected(failures, evaluateAtPressureAndEntropy(pure, laws, meltingPressurePascals, outside),
                          unsupportedState, "Entropy outside the temperature range");
    }
    ComponentLaw defective[]{inert};
    constexpr world::ComponentMass solid[]{{25, 1}};
    defective[0].evaluate = [](double, double,
                               EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        return ComponentEquilibrium{{0, 100e-6, 0, 0, 42}};
    };
    mixture::rejected(failures, evaluateAtPressureAndEntropy(solid, defective, meltingPressurePascals, 42),
                      ambiguousState, "Constant entropy leaves temperature unresolved");
    defective[0].evaluate = [](double, double,
                               EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        return ComponentEquilibrium{{0, 100e-6, 0, 0, 42}, PhaseProperties{0, 90e-6, 0, 1000, 42}};
    };
    mixture::rejected(failures, evaluateAtPressureAndEntropy(solid, defective, meltingPressurePascals, 42),
                      ambiguousState, "Equal entropy leaves endpoint shares unresolved");
}
} // namespace

int runIsentropicTests() {
    int failures = 0;
    checkQuarterMelt(failures);
    checkMixture(failures);
    checkCoexistence(failures);
    checkRejections(failures);
    checkIsentropicIronIntersections(failures);
    checkIsentropicCoverage(failures);
    checkEntropyResolution(failures);
    return failures;
}
} // namespace derivean::simulation::test
