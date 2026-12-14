#include "SimulationTestSupport.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <cmath>
#include <format>
#include <initializer_list>
#include <limits>
#include <utility>

namespace derivean::simulation::test {
void checkIronMeasurements(int& failures, const thermodynamics::ComponentLaw& law);

namespace {
using thermodynamics::ComponentLaw;
using thermodynamics::EvaluationPurpose;
using thermodynamics::PhaseProperties;
using thermodynamics::ThermodynamicFailure;
constexpr auto occupied = EvaluationPurpose::occupiedVolume;
constexpr auto reference = EvaluationPurpose::condensedReference;

double volume(const PhaseProperties& phase) {
    return phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram;
}

void checkState(int& failures, const ComponentLaw& law, double pressure, double temperature, double liquidFraction,
                double density, double energy, double entropy) {
    const auto description = std::format("Fe at {} Pa and {} K", pressure, temperature);
    const auto state = law.evaluate(pressure, temperature, pressure == 0. ? reference : occupied);
    requireSimulationCondition(failures, state && !state->upper, description.c_str());
    if (!state) {
        return;
    }
    const auto& phase = state->lower;
    requireSimulationCondition(failures,
                               phase.liquidMassFraction == liquidFraction &&
                                   (phase.solidVolumeCubicMetersPerKilogram == 0.) == (liquidFraction == 1.) &&
                                   (phase.liquidVolumeCubicMetersPerKilogram == 0.) == (liquidFraction == 0.),
                               description.c_str());
    requireSimulationNear(failures, description.c_str(), 1. / volume(phase), density, 2.e-7, "kg/m^3");
    requireSimulationNear(failures, description.c_str(), phase.specificInternalEnergyJoulesPerKilogram, energy, 2.e-5,
                          "J/kg");
    requireSimulationNear(failures, description.c_str(), phase.specificEntropyJoulesPerKilogramKelvin, entropy, 2.e-8,
                          "J/(kg K)");
}

void checkCrossings(int& failures, const ComponentLaw& law, double pressure, std::initializer_list<double> expected) {
    const auto range = law.temperatureRange(pressure, occupied);
    const auto label = std::format("Fe crossings at {} Pa", pressure);
    requireSimulationCondition(failures, range && range->transitionTemperaturesKelvin.size() == expected.size(),
                               label.c_str());
    if (!range || range->transitionTemperaturesKelvin.size() != expected.size()) {
        return;
    }
    auto target = expected.begin();
    for (const double temperature : range->transitionTemperaturesKelvin) {
        requireSimulationNear(failures, label.c_str(), temperature, *target++, 1.e-7, "K");
        const auto description = std::format("Fe at {} Pa, {} K", pressure, temperature);
        const auto endpoints = law.evaluate(pressure, temperature, occupied);
        const auto colder = law.evaluate(pressure, temperature - 1.e-4, occupied);
        const auto hotter = law.evaluate(pressure, temperature + 1.e-4, occupied);
        const bool complete = endpoints && endpoints->upper && colder && !colder->upper && hotter && !hotter->upper;
        requireSimulationCondition(failures, complete, description.c_str());
        if (!complete) {
            continue;
        }
        const auto preceding = law.evaluate(pressure, std::nextafter(temperature, 0.), occupied);
        const auto following = law.evaluate(pressure, std::nextafter(temperature, 6000.), occupied);
        requireSimulationCondition(failures,
                                   preceding && !preceding->upper && following && !following->upper &&
                                       std::abs(volume(preceding->lower) - volume(endpoints->lower)) < 1.e-15 &&
                                       std::abs(volume(following->lower) - volume(*endpoints->upper)) < 1.e-15,
                                   std::format("{} has single adjacent limits", description).c_str());
        const auto& first = endpoints->lower;
        const auto& second = *endpoints->upper;
        const double change =
            second.specificInternalEnergyJoulesPerKilogram - first.specificInternalEnergyJoulesPerKilogram;
        const double work = pressure * (volume(second) - volume(first));
        const double heat = temperature * (second.specificEntropyJoulesPerKilogramKelvin -
                                           first.specificEntropyJoulesPerKilogramKelvin);
        requireSimulationNear(failures, description.c_str(), change + work, heat, 1.e-6, "J/kg");
        requireSimulationCondition(
            failures,
            heat > 0. &&
                colder->lower.specificInternalEnergyJoulesPerKilogram < first.specificInternalEnergyJoulesPerKilogram &&
                hotter->lower.specificInternalEnergyJoulesPerKilogram >
                    second.specificInternalEnergyJoulesPerKilogram &&
                first.liquidMassFraction == 0. &&
                second.liquidMassFraction == (temperature == range->transitionTemperaturesKelvin.back() ? 1. : 0.),
            description.c_str());
    }
}

void checkLimits(int& failures, const ComponentLaw& law) {
    const auto reject = [&](double pressure, double temperature, EvaluationPurpose purpose,
                            ThermodynamicFailure expected) {
        const auto result = law.evaluate(pressure, temperature, purpose);
        const auto description =
            std::format("Reject Fe at {} Pa, {} K with component and reason", pressure, temperature);
        requireSimulationCondition(failures,
                                   !result && result.error().failure == expected && !result.error().reason.empty() &&
                                       result.error().components.size() == 1 &&
                                       result.error().components.front() == thermodynamics::ironComponent,
                                   description.c_str());
    };
    constexpr auto invalid = ThermodynamicFailure::invalidInput;
    constexpr auto unsupported = ThermodynamicFailure::unsupportedState;
    reject(-1., 2400., occupied, invalid);
    reject(std::numeric_limits<double>::infinity(), 2400., occupied, invalid);
    reject(1.e5, std::numeric_limits<double>::quiet_NaN(), occupied, invalid);
    reject(1.e5, 0., occupied, invalid);
    reject(0., std::numeric_limits<double>::quiet_NaN(), occupied, invalid);
    reject(300.e9, -10., occupied, invalid);
    reject(300.e9, 2400., occupied, unsupported);
    reject(300.e9, 2400., reference, invalid);
    reject(1.e5, 2400., reference, invalid);
    reject(0., 2400., occupied, unsupported);
    reject(0., 2500.01, reference, unsupported);
    reject(1.e5, 298., occupied, unsupported);
    reject(208.1e9 + 1., 4000., occupied, unsupported);
    reject(208.1e9, 6000.01, occupied, unsupported);
    reject(1000., 2400., occupied, unsupported);
    reject(1000., 2500., occupied, unsupported);
    reject(2000., 2500., occupied, unsupported);
    for (const double pressure : {law.minimumPressurePascals, 1000., 2000., 1.e5, 10.e9, law.maximumPressurePascals}) {
        const auto range = law.temperatureRange(pressure, occupied);
        const auto description = std::format("Inclusive Fe domain at {} Pa", pressure);
        requireSimulationCondition(failures,
                                   range && law.evaluate(pressure, range->minimumTemperatureKelvin, occupied) &&
                                       law.evaluate(pressure, range->maximumTemperatureKelvin, occupied),
                                   description.c_str());
        if (range) {
            reject(pressure, std::nextafter(range->maximumTemperatureKelvin, 7000.), occupied, unsupported);
        }
    }
    requireSimulationCondition(failures,
                               law.evaluate(2000., 2400., occupied) && law.evaluate(100000., 2400., occupied) &&
                                   law.evaluate(100000., 2500., occupied),
                               "Pure Fe vapor limit permits 2 kPa at 2400 K and 100 kPa at 2400 and 2500 K");
    for (auto [pressure, temperature] :
         {std::pair{5.360282531469134e9, 2001.328160071232}, std::pair{7.345338843342637e9, 830.0449904259013},
          std::pair{79.68363932458019e9, 3197.847146977273}}) {
        reject(pressure, temperature, occupied, unsupported);
        const auto range = law.temperatureRange(pressure, occupied);
        requireSimulationCondition(failures, range.has_value(), "Resolve Fe away from the triple temperature");
        if (range) {
            unsigned edges = 0;
            for (double boundary : range->transitionTemperaturesKelvin) {
                if (std::abs(boundary - temperature) > 2.e-6) {
                    continue;
                }
                const auto edge = law.evaluate(pressure, boundary, occupied);
                requireSimulationCondition(failures, edge && !edge->upper, "Nearest supported Fe state has one limit");
                reject(pressure, std::nextafter(boundary, temperature), occupied, unsupported);
                ++edges;
            }
            requireSimulationCondition(failures, edges == 2, "Both sides of the Fe triple exclusion are explicit");
        }
        for (const double offset : {-100., 100.}) {
            const auto nearby = law.temperatureRange(pressure + offset, occupied);
            requireSimulationCondition(failures, nearby.has_value(),
                                       "Resolvable Fe crossings either side of triple point");
            if (nearby) {
                for (const auto boundary : nearby->transitionTemperaturesKelvin) {
                    const auto state = law.evaluate(pressure + offset, boundary, occupied);
                    requireSimulationCondition(failures, state && state->upper,
                                               "Resolvable Fe transition has both limits");
                }
            }
        }
    }
}

void checkDerivatives(int& failures, const ComponentLaw& law, double pressure, double temperature) {
    const auto state = law.evaluate(pressure, temperature, occupied);
    const auto colder = law.evaluate(pressure, temperature - 0.1, occupied);
    const auto hotter = law.evaluate(pressure, temperature + 0.1, occupied);
    const auto expanded = law.evaluate(pressure - 1.e6, temperature, occupied);
    const auto compressed = law.evaluate(pressure + 1.e6, temperature, occupied);
    const auto label = std::format("Fe stability at {} Pa and {} K", pressure, temperature);
    if (!state || !colder || !hotter || !expanded || !compressed) {
        requireSimulationCondition(failures, false, label.c_str());
        return;
    }
    const auto gibbs = [](const PhaseProperties& phase, double pressurePascals, double temperatureKelvin) {
        return phase.specificInternalEnergyJoulesPerKilogram + pressurePascals * volume(phase) -
               temperatureKelvin * phase.specificEntropyJoulesPerKilogramKelvin;
    };
    const double derivativePressure = (gibbs(compressed->lower, pressure + 1.e6, temperature) -
                                       gibbs(expanded->lower, pressure - 1.e6, temperature)) /
                                      2.e6;
    const double derivativeTemperature =
        (gibbs(hotter->lower, pressure, temperature + 0.1) - gibbs(colder->lower, pressure, temperature - 0.1)) / 0.2;
    requireSimulationNear(failures, label.c_str(), derivativePressure, volume(state->lower), 3.e-13, "m^3/kg");
    requireSimulationNear(failures, label.c_str(), -derivativeTemperature,
                          state->lower.specificEntropyJoulesPerKilogramKelvin, 2.e-5, "J/(kg K)");
    const double heatCapacity =
        temperature *
        (hotter->lower.specificEntropyJoulesPerKilogramKelvin - colder->lower.specificEntropyJoulesPerKilogramKelvin) /
        0.2;
    const double thermalExpansion = (volume(hotter->lower) - volume(colder->lower)) / 0.2;
    const double compression = (volume(expanded->lower) - volume(compressed->lower)) / 2.e6;
    requireSimulationCondition(
        failures, compression > 0. && heatCapacity * compression > temperature * thermalExpansion * thermalExpansion,
        label.c_str());
}
} // namespace

int runIronTests() {
    int failures = 0;
    const auto law = thermodynamics::ironLaw();
    checkLimits(failures, law);
    checkIronMeasurements(failures, law);
    // Independent differentiation of the Helmholtz functions at 35 and 48 decimal digits, docs/iron.md.
    checkState(failures, law, 0., 2400., 1., 6577.477951506, 1967473.78107642, 2036.032859956);
    checkState(failures, law, 1.e5, 1900., 1., 6962.103803611, 1507820.12131558, 1822.454195765);
    checkState(failures, law, 1.e9, 1000., 0., 7696.650136089, 582341.30357796, 1194.243573619);
    checkState(failures, law, 1.e9, 1043., 0., 7680.889859139, 625761.38839144, 1237.001058487);
    checkState(failures, law, 794112906.7208626, 1054.097399730215, 0., 7665.551363713, 636986.38889127,
               1247.929501101);
    checkState(failures, law, 10.e9, 700., 0., 8532.338188407, 449726.81637533, 952.674960073);
    checkState(failures, law, 15.e9, 1800., 0., 8190.333661080, 1064485.56150890, 1522.906456388);
    checkState(failures, law, 15.e9, 2600., 1., 7655.648636711, 1828925.40028628, 1926.135117736);
    checkState(failures, law, 21.e9, 2700., 1., 7939.591989231, 1884392.88946781, 1915.507173294);
    checkState(failures, law, 127.9736e9, 2976., 0., 11041.763805526, 2843378.69724923, 1518.090604326);
    checkState(failures, law, 132.2e9, 3900., 1., 10789.066574283, 3939232.32051866, 1901.667160277);
    checkState(failures, law, 200.e9, 4000., 0., 11998.227254003, 4515158.21330728, 1663.163461668);
    checkState(failures, law, 208.1e9, 6000., 1., 11746.894335087, 6427063.36815416, 2151.223889492);
    checkCrossings(failures, law, 1.e9, {1053.2734336191, 1691.5643069722, 1849.4587099392});
    checkCrossings(failures, law, 6.e9, {871.3676732808, 2022.6443264647});
    checkCrossings(failures, law, 79.4e9, {3191.2695840077, 3194.8972636142});
    checkCrossings(failures, law, 10.e9, {634.0038314002, 976.5467170794, 2145.6491614628});
    checkCrossings(failures, law, 132.2e9, {3745.8671430984});
    checkCrossings(failures, law, 208.1e9, {4196.0239530006});
    checkDerivatives(failures, law, 1.e9, 900.);
    checkDerivatives(failures, law, 15.e9, 1800.);
    checkDerivatives(failures, law, 132.2e9, 3500.);
    checkDerivatives(failures, law, 132.2e9, 3900.);
    return failures;
}
} // namespace derivean::simulation::test
