#include "hydrostatic-material/fn/Material.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "mixture/Checks.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <numeric>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;
constexpr auto occupied = EvaluationPurpose::occupiedVolume;

void checkGapEdges(int& failures, double pressure, double intersectionTemperature) {
    const ComponentLaw laws[]{ironLaw()};
    const world::ComponentMass pure[]{{laws[0].component, 1}};
    const auto composition = thermodynamics::mixture::bindComposition(pure, laws);
    const auto iron = laws[0].temperatureRange(pressure, occupied);
    const auto silicate = forsteriteLaw().temperatureRange(pressure, occupied);
    const auto details = std::format("Fe gap at {} Pa, {} K", pressure, intersectionTemperature);
    if (!composition || !iron || !silicate) {
        requireSimulationCondition(failures, false, details.c_str());
        return;
    }
    for (double boundary : silicate->transitionTemperaturesKelvin) {
        requireSimulationCondition(failures, std::abs(boundary - intersectionTemperature) > 1e-6,
                                   "No Mg₂SiO₄ transition lies in the excluded Fe interval");
    }
    unsigned edges = 0;
    for (double boundary : iron->transitionTemperaturesKelvin) {
        if (std::abs(boundary - intersectionTemperature) > 2e-6) {
            continue;
        }
        ++edges;
        const double direction = boundary < intersectionTemperature ? 1. : -1.;
        const auto edge = laws[0].evaluate(pressure, boundary, occupied);
        const auto inside = laws[0].evaluate(pressure, std::nextafter(boundary, intersectionTemperature), occupied);
        if (!edge || edge->upper || inside || inside.error().failure != ThermodynamicFailure::unsupportedState) {
            requireSimulationCondition(failures, false, details.c_str());
            continue;
        }
        const auto& phase = edge->lower;
        const double entropy = phase.specificEntropyJoulesPerKilogramKelvin;
        const auto endpoint = evaluateAtPressureAndEntropy(pure, laws, pressure, entropy);
        requireSimulationCondition(failures, endpoint && endpoint->temperatureKelvin == boundary, details.c_str());
        const double excludedEntropy = std::nextafter(entropy, entropy + direction);
        mixture::rejected(failures, evaluateAtPressureAndEntropy(pure, laws, pressure, excludedEntropy),
                          ThermodynamicFailure::unsupportedState, "One entropy spacing inside the Fe gap");
        const double volume = phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram;
        const double energy = phase.specificInternalEnergyJoulesPerKilogram;
        const auto isobar = thermodynamics::mixture::solveIsobar(*composition, {volume, energy}, pressure);
        requireSimulationCondition(failures,
                                   isobar && isobar->temperatureKelvin == boundary && !isobar->outsideTemperatureRange,
                                   details.c_str());
        // At fixed pressure and volume, moving U by one spacing of H moves the enthalpy by the same amount.
        const double enthalpy = energy + pressure * volume;
        const double step = std::nextafter(enthalpy, enthalpy + direction) - enthalpy;
        const auto excluded = thermodynamics::mixture::solveIsobar(*composition, {volume, energy + step}, pressure);
        requireSimulationCondition(failures,
                                   !excluded && excluded.error().failure == ThermodynamicFailure::unsupportedState,
                                   "One enthalpy spacing inside the Fe gap");
    }
    requireSimulationCondition(failures, edges == 2, details.c_str());
}

void checkExcludedTemperature(int& failures, double pressure, double intersectionTemperature) {
    const ComponentLaw laws[]{ironLaw()};
    const world::ComponentMass pure[]{{laws[0].component, 1}};
    checkGapEdges(failures, pressure, intersectionTemperature);
    const auto direct = [&](double temperature) {
        return laws[0].evaluate(pressure, temperature, occupied);
    };
    const auto colder = direct(intersectionTemperature - 2e-6);
    const auto hotter = direct(intersectionTemperature + 2e-6);
    const auto details = std::format("Fe triple pressure {} Pa near {} K", pressure, intersectionTemperature);
    requireSimulationCondition(failures, colder && hotter && !colder->upper && !hotter->upper, details.c_str());
    if (!colder || !hotter) {
        return;
    }
    const double entropy = std::midpoint(colder->lower.specificEntropyJoulesPerKilogramKelvin,
                                         hotter->lower.specificEntropyJoulesPerKilogramKelvin);
    mixture::rejected(failures, evaluateAtPressureAndEntropy(pure, laws, pressure, entropy),
                      ThermodynamicFailure::unsupportedState, "No interpolation through excluded Fe equilibrium");
    mixture::rejected(failures, evaluateAtPressureAndTemperature(pure, laws, pressure, intersectionTemperature),
                      ThermodynamicFailure::unsupportedState, "No Fe state at unresolved three-branch intersection");
    const auto shell = hydrostatic::evaluateMaterial({pure, 0.5, pressure, 2400, {}, entropy});
    requireSimulationCondition(failures,
                               !shell && shell.error().failure == ThermodynamicFailure::unsupportedState &&
                                   shell.error().components == std::vector<std::uint32_t>{laws[0].component},
                               "No shell pressure adjustment to bypass an excluded entropy");
    const auto volume = [](const PhaseProperties& phase) {
        return phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram;
    };
    const double volumeCubicMeters = std::midpoint(volume(colder->lower), volume(hotter->lower));
    const double energyJoules = std::midpoint(colder->lower.specificInternalEnergyJoulesPerKilogram,
                                              hotter->lower.specificInternalEnergyJoulesPerKilogram);
    const auto composition = thermodynamics::mixture::bindComposition(pure, laws);
    requireSimulationCondition(failures, composition.has_value(), details.c_str());
    if (composition) {
        const auto enthalpy =
            thermodynamics::mixture::solveIsobar(*composition, {volumeCubicMeters, energyJoules}, pressure);
        requireSimulationCondition(failures,
                                   !enthalpy && enthalpy.error().failure == ThermodynamicFailure::unsupportedState &&
                                       enthalpy.error().components == std::vector<std::uint32_t>{laws[0].component},
                                   "No enthalpy interpolation through excluded Fe equilibrium");
    }
    const auto recovery = recoverFromVolumeAndEnergy(pure, laws, volumeCubicMeters, energyJoules);
    mixture::rejected(failures, recovery, ThermodynamicFailure::unsupportedState, details.c_str());
    for (double offset : {-1., 1.}) {
        const double temperature = intersectionTemperature + offset;
        const auto phase = direct(temperature);
        if (!phase || phase->upper) {
            requireSimulationCondition(failures, false, details.c_str());
            continue;
        }
        const auto result =
            evaluateAtPressureAndEntropy(pure, laws, pressure, phase->lower.specificEntropyJoulesPerKilogramKelvin);
        if (mixture::accepted(failures, result, details.c_str())) {
            requireSimulationNear(failures, details.c_str(), result->temperatureKelvin, temperature, 1e-9, "K");
        }
    }
}

void checkHotIsentrope(int& failures, double pressure, double lower, double upper) {
    const ComponentLaw laws[]{ironLaw(), forsteriteLaw()};
    const world::ComponentMass masses[]{{laws[0].component, 0.3}, {laws[1].component, 0.7}};
    const auto reference =
        evaluateAtPressureAndTemperature(masses, laws, 0, 2400, {}, EvaluationPurpose::condensedReference);
    const auto details = std::format("30/70, 2400 K potential temperature at Fe triple pressure {} Pa", pressure);
    if (!mixture::accepted(failures, reference, details.c_str())) {
        return;
    }
    const double entropy = reference->specificEntropyJoulesPerKilogramKelvin;
    // Independent bisection of the two direct laws in a hot interval with unique component states.
    double volume = 0;
    double energy = 0;
    double temperature = 0;
    double actual = 0;
    for (unsigned iteration = 0; iteration < 48; ++iteration) {
        temperature = std::midpoint(lower, upper);
        const auto iron = laws[0].evaluate(pressure, temperature, occupied);
        const auto silicate = laws[1].evaluate(pressure, temperature, occupied);
        if (!iron || !silicate || iron->upper || silicate->upper || iron->lower.liquidMassFraction != 1) {
            requireSimulationCondition(failures, false, details.c_str());
            return;
        }
        const auto& metal = iron->lower;
        const auto& mineral = silicate->lower;
        actual =
            0.3 * metal.specificEntropyJoulesPerKilogramKelvin + 0.7 * mineral.specificEntropyJoulesPerKilogramKelvin;
        volume = 0.3 * metal.liquidVolumeCubicMetersPerKilogram +
                 0.7 * (mineral.liquidVolumeCubicMetersPerKilogram + mineral.solidVolumeCubicMetersPerKilogram);
        energy =
            0.3 * metal.specificInternalEnergyJoulesPerKilogram + 0.7 * mineral.specificInternalEnergyJoulesPerKilogram;
        if (actual < entropy) {
            lower = temperature;
        } else {
            upper = temperature;
        }
    }
    requireSimulationNear(failures, details.c_str(), actual, entropy, 1e-10, "J/(kg K)");
    const auto result = evaluateAtPressureAndEntropy(masses, laws, pressure, entropy);
    if (mixture::accepted(failures, result, details.c_str())) {
        requireSimulationNear(failures, details.c_str(), result->temperatureKelvin, temperature, 1e-9, "K");
        requireSimulationNear(failures, details.c_str(), result->volumeCubicMeters, volume, 1e-16, "m³");
        requireSimulationNear(failures, details.c_str(), result->internalEnergyJoules, energy, 1e-6, "J");
    }
    const auto shell = hydrostatic::evaluateMaterial({masses, 0.5, pressure, 2400, {}, entropy});
    requireSimulationCondition(failures, shell && !shell->pressurePascals && shell->temperatureKelvin,
                               "Shell uses its requested pressure and resolves its local temperature");
    if (shell && shell->temperatureKelvin) {
        requireSimulationNear(failures, details.c_str(), *shell->temperatureKelvin, temperature, 1e-9, "K");
        requireSimulationNear(failures, details.c_str(), shell->specificVolumeCubicMetersPerKilogram, volume, 1e-16,
                              "m³/kg");
        requireSimulationNear(failures, details.c_str(), shell->specificInternalEnergyJoulesPerKilogram, energy, 1e-6,
                              "J/kg");
    }
    const auto forward = evaluateAtPressureAndTemperature(masses, laws, pressure, temperature);
    if (mixture::accepted(failures, forward, details.c_str())) {
        requireSimulationNear(failures, details.c_str(), forward->volumeCubicMeters, volume, 1e-18, "m³");
        requireSimulationNear(failures, details.c_str(), forward->internalEnergyJoules, energy, 1e-8, "J");
    }
    const auto recovery = recoverFromVolumeAndEnergy(masses, laws, volume, energy);
    if (mixture::accepted(failures, recovery, details.c_str())) {
        requireSimulationNear(failures, details.c_str(), recovery->pressurePascals, pressure, 0.05, "Pa");
        requireSimulationNear(failures, details.c_str(), recovery->temperatureKelvin, temperature, 1e-6, "K");
    }
}
} // namespace

void checkIsentropicIronIntersections(int& failures) {
    for (double offset : {-2., 0., 2.}) {
        checkExcludedTemperature(failures, 5.360282531469134e9 + offset, 2001.328160071232);
        checkExcludedTemperature(failures, 7.345338843342637e9 + offset, 830.0449904259013);
        checkExcludedTemperature(failures, 79.68363932458019e9 + offset, 3197.847146977273);
        checkHotIsentrope(failures, 5.360282531469134e9 + offset, 2500, 2700);
        checkHotIsentrope(failures, 7.345338843342637e9 + offset, 2500, 2700);
        checkHotIsentrope(failures, 79.68363932458019e9 + offset, 4000, 4200);
        if (offset != 0) {
            for (const auto& [pressure, temperature] :
                 {std::pair{5.360282531469134e9, 2001.328160071232}, std::pair{7.345338843342637e9, 830.0449904259013},
                  std::pair{79.68363932458019e9, 3197.847146977273}}) {
                const double outside = std::nextafter(pressure + offset, pressure + 2 * offset);
                const auto resolved = ironLaw().evaluate(outside, temperature, occupied);
                requireSimulationCondition(
                    failures, resolved.has_value(),
                    std::format("First pressure outside Fe gap at {} Pa, {} K", outside, temperature).c_str());
                const double lower = pressure > 50e9 ? 4000 : 2500;
                checkHotIsentrope(failures, outside, lower, lower + 200);
            }
        }
    }
}
} // namespace derivean::simulation::test
