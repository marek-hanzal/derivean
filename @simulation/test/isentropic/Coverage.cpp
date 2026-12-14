#include "isentropic/fn/Isentropic.hpp"
#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;
constexpr auto occupied = EvaluationPurpose::occupiedVolume;

void checkDeepMelt(int& failures, const ComponentLaw& iron, const ComponentLaw& silicate, double ironMass,
                   double entropy, const ThermodynamicState& state) {
    const double pressure = state.pressurePascals;
    const auto metal = iron.evaluate(pressure, state.temperatureKelvin, occupied);
    const auto mineral = silicate.evaluate(pressure, state.temperatureKelvin, occupied);
    const auto details = std::format("{} kg Fe in 1 kg at {} Pa and {} J/(kg K)", ironMass, pressure, entropy);
    if (!metal || metal->upper || !mineral || !mineral->upper) {
        requireSimulationCondition(failures, false, details.c_str());
        return;
    }
    const auto& solid = mineral->lower;
    const auto& partial = *mineral->upper;
    const double silicateMass = 1 - ironMass;
    // Subtract the entire metal entropy before applying the pure-component balance.
    const double mineralEntropy =
        (entropy - ironMass * metal->lower.specificEntropyJoulesPerKilogramKelvin) / silicateMass;
    const double increase = mineralEntropy - solid.specificEntropyJoulesPerKilogramKelvin;
    const double share =
        increase / (partial.specificEntropyJoulesPerKilogramKelvin - solid.specificEntropyJoulesPerKilogramKelvin);
    requireSimulationCondition(failures,
                               share > 0 && share < 1 && solid.liquidMassFraction == 0 &&
                                   partial.liquidMassFraction > 0 && partial.liquidMassFraction < 1 &&
                                   metal->lower.liquidMassFraction == 1,
                               details.c_str());
    const auto& phases = state.components.at(1);
    requireSimulationNear(failures, details.c_str(), state.components.at(0).liquidMassKilograms, ironMass, 1e-14,
                          "kg Fe");
    requireSimulationNear(failures, details.c_str(), phases.liquidMassKilograms,
                          share * partial.liquidMassFraction * silicateMass, 1e-14, "kg silicate melt");
    requireSimulationNear(failures, details.c_str(), phases.liquidVolumeCubicMeters,
                          share * partial.liquidVolumeCubicMetersPerKilogram * silicateMass, 1e-17, "m³ silicate melt");
    const double baseVolume = ironMass * metal->lower.liquidVolumeCubicMetersPerKilogram +
                              silicateMass * solid.solidVolumeCubicMetersPerKilogram;
    const double baseEnergy = ironMass * metal->lower.specificInternalEnergyJoulesPerKilogram +
                              silicateMass * solid.specificInternalEnergyJoulesPerKilogram;
    const double enthalpyChange =
        state.internalEnergyJoules - baseEnergy + pressure * (state.volumeCubicMeters - baseVolume);
    requireSimulationNear(failures, details.c_str(), enthalpyChange, state.temperatureKelvin * increase * silicateMass,
                          2e-6, "J at coexistence");
}

void checkProfile(int& failures, double ironMass, double potentialTemperature, double lowestWholePascal) {
    const auto iron = ironLaw();
    const auto silicate = forsteriteLaw();
    const ComponentLaw laws[]{iron, silicate};
    const world::ComponentMass masses[]{{iron.component, ironMass}, {silicate.component, 1 - ironMass}};
    const auto reference = evaluateAtPressureAndTemperature(masses, laws, 0, potentialTemperature, {},
                                                            EvaluationPurpose::condensedReference);
    if (!mixture::accepted(failures, reference, "Unique condensed reference at zero pressure")) {
        return;
    }
    const double entropy = reference->specificEntropyJoulesPerKilogramKelvin;
    const double maximum = std::min(iron.maximumPressurePascals, silicate.maximumPressurePascals);
    for (double pressure :
         {0., lowestWholePascal - 1., std::nextafter(maximum, std::numeric_limits<double>::infinity())}) {
        mixture::rejected(failures, evaluateAtPressureAndEntropy(masses, laws, pressure, entropy),
                          ThermodynamicFailure::unsupportedState,
                          std::format("Uncovered {} Pa, {} J/(kg K)", pressure, entropy).c_str());
    }
    for (double pressure : {lowestWholePascal, 1e5, 10e9, 24e9, 100e9, 160e9, maximum}) {
        const auto result = evaluateAtPressureAndEntropy(masses, laws, pressure, entropy);
        const auto details = std::format("{} kg Fe in 1 kg at {} Pa and {} J/(kg K)", ironMass, pressure, entropy);
        if (!mixture::accepted(failures, result, details.c_str())) {
            continue;
        }
        requireSimulationCondition(failures,
                                   result->purpose == occupied && result->pressurePascals == pressure &&
                                       result->temperatureKelvin > potentialTemperature,
                                   details.c_str());
        requireSimulationNear(failures, details.c_str(), result->specificEntropyJoulesPerKilogramKelvin, entropy, 1e-11,
                              "J/(kg K)");
        if (pressure == 160e9) {
            checkDeepMelt(failures, iron, silicate, ironMass, entropy, *result);
        }
        if (currentTest.verbose) {
            std::printf("[isentropic] %.2f Fe, %.0f K reference, %.12g Pa, %.12g K, %.12g kg liquid silicate\n",
                        ironMass, potentialTemperature, pressure, result->temperatureKelvin,
                        result->components.at(1).liquidMassKilograms);
        }
    }
}
} // namespace

void checkIsentropicCoverage(int& failures) {
    checkProfile(failures, 0.30, 2400, 1507);
    checkProfile(failures, 0.31, 2400, 1507);
    checkProfile(failures, 0.30, 2500, 3127);
}
} // namespace derivean::simulation::test
