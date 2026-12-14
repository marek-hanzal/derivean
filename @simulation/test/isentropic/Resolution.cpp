#include "isentropic/fn/Isentropic.hpp"
#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

template <auto law>
std::expected<ComponentEquilibrium, ThermodynamicError> relativeEntropy(double pressure, double temperature,
                                                                        EvaluationPurpose purpose) {
    auto state = law().evaluate(pressure, temperature, purpose);
    if (!state) {
        return state;
    }
    const auto reference = law().evaluate(0, 2400, EvaluationPurpose::condensedReference);
    if (!reference) {
        return std::unexpected(reference.error());
    }
    const double offset = reference->lower.specificEntropyJoulesPerKilogramKelvin;
    state->lower.specificEntropyJoulesPerKilogramKelvin -= offset;
    if (state->upper) {
        state->upper->specificEntropyJoulesPerKilogramKelvin -= offset;
    }
    return state;
}
} // namespace

void checkEntropyResolution(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const world::ComponentMass masses[]{{laws[0].component, 0.3}, {laws[1].component, 0.7}};
    auto shifted = laws;
    shifted[0].evaluate = relativeEntropy<ironLaw>;
    shifted[1].evaluate = relativeEntropy<forsteriteLaw>;
    constexpr auto reference = EvaluationPurpose::condensedReference;
    const auto original = evaluateAtPressureAndTemperature(masses, laws, 0, 2400, {}, reference);
    const auto zero = evaluateAtPressureAndTemperature(masses, shifted, 0, 2400, {}, reference);
    requireSimulationCondition(failures, original && zero && zero->specificEntropyJoulesPerKilogramKelvin == 0,
                               "Set each component entropy to zero at the same condensed reference");
    if (!original || !zero) {
        return;
    }
    for (int pressureMegapascals = 19130; pressureMegapascals <= 19280; ++pressureMegapascals) {
        const double pressure = pressureMegapascals * 1e6;
        const auto expected =
            evaluateAtPressureAndEntropy(masses, laws, pressure, original->specificEntropyJoulesPerKilogramKelvin);
        const auto actual = evaluateAtPressureAndEntropy(masses, shifted, pressure, 0);
        const auto details = std::format("30/70, 1 kg, 2400 K reference, shifted entropy at {} Pa", pressure);
        if (!mixture::accepted(failures, expected, details.c_str()) ||
            !mixture::accepted(failures, actual, details.c_str())) {
            continue;
        }
        requireSimulationNear(failures, details.c_str(), actual->specificEntropyJoulesPerKilogramKelvin, 0, 1e-11,
                              "J/(kg K)");
        requireSimulationNear(failures, details.c_str(), actual->temperatureKelvin, expected->temperatureKelvin, 1e-9,
                              "K");
        requireSimulationNear(failures, details.c_str(), actual->volumeCubicMeters, expected->volumeCubicMeters, 1e-16,
                              "m³");
        requireSimulationNear(failures, details.c_str(), actual->internalEnergyJoules, expected->internalEnergyJoules,
                              1e-6, "J");
        for (std::size_t index = 0; index < laws.size(); ++index) {
            requireSimulationNear(failures, details.c_str(), actual->components.at(index).liquidMassKilograms,
                                  expected->components.at(index).liquidMassKilograms, 1e-13, "kg liquid");
        }
    }
}
} // namespace derivean::simulation::test
