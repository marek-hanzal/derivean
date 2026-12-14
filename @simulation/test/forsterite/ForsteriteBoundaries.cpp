#include "SimulationTestSupport.hpp"
#include "forsterite/fn/Melting.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;
constexpr auto occupied = EvaluationPurpose::occupiedVolume;

double volume(const PhaseProperties& phase) {
    return phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram;
}

void checkTransition(int& failures, double pressurePascals, double temperatureKelvin) {
    const auto law = forsteriteLaw();
    const auto inputs = std::format("Mg2SiO4 transition {} Pa {:.16g} K", pressurePascals, temperatureKelvin);
    const auto at = law.evaluate(pressurePascals, temperatureKelvin, occupied);
    const auto before = law.evaluate(pressurePascals, std::nextafter(temperatureKelvin, 0.), occupied);
    const auto after = law.evaluate(pressurePascals, std::nextafter(temperatureKelvin, 7000.), occupied);
    requireSimulationCondition(failures, at && before && after && !before->upper && !after->upper, inputs.c_str());
    if (!at || !before || !after) {
        return;
    }
    const auto& lower = at->lower;
    const auto& upper = at->upper ? *at->upper : lower;
    const double entropy = upper.specificEntropyJoulesPerKilogramKelvin - lower.specificEntropyJoulesPerKilogramKelvin;
    const double latent = upper.specificInternalEnergyJoulesPerKilogram - lower.specificInternalEnergyJoulesPerKilogram;
    const double work = pressurePascals * (volume(upper) - volume(lower));
    requireSimulationNear(failures, inputs.c_str(), latent + work, temperatureKelvin * entropy, 2.e-6, "J/kg");
    requireSimulationCondition(failures, at->upper ? entropy > 0. : lower.liquidMassFraction == 1., inputs.c_str());
    requireSimulationNear(failures, (inputs + " below").c_str(), before->lower.specificInternalEnergyJoulesPerKilogram,
                          lower.specificInternalEnergyJoulesPerKilogram, 2.e-6, "J/kg");
    requireSimulationNear(failures, (inputs + " above").c_str(), after->lower.specificInternalEnergyJoulesPerKilogram,
                          upper.specificInternalEnergyJoulesPerKilogram, 2.e-6, "J/kg");
    requireSimulationNear(failures, (inputs + " below").c_str(), before->lower.liquidMassFraction,
                          lower.liquidMassFraction, 1.e-12, "kg/kg");
    requireSimulationNear(failures, (inputs + " above").c_str(), after->lower.liquidMassFraction,
                          upper.liquidMassFraction, 1.e-12, "kg/kg");
}

void checkIsobar(int& failures, double pressurePascals, std::size_t count) {
    const auto range = forsteriteLaw().temperatureRange(pressurePascals, occupied);
    const auto inputs = std::format("Mg2SiO4 {} Pa expects {} transitions", pressurePascals, count);
    requireSimulationCondition(failures, range && range->transitionTemperaturesKelvin.size() == count, inputs.c_str());
    if (!range || range->transitionTemperaturesKelvin.size() != count) {
        return;
    }
    double previous = range->minimumTemperatureKelvin;
    for (const double transition : range->transitionTemperaturesKelvin) {
        requireSimulationCondition(failures, previous < transition && transition < range->maximumTemperatureKelvin,
                                   inputs.c_str());
        checkTransition(failures, pressurePascals, transition);
        previous = transition;
    }
    const auto& boundaries = range->transitionTemperaturesKelvin;
    if (pressurePascals == 9.7e9) {
        requireSimulationNear(failures, "Presnall and Walter 9.7 GPa", boundaries.front(), 2523., 30., "K");
    } else if (pressurePascals == 99.1e9) {
        requireSimulationNear(failures, "Baron MB_E32 99.1 GPa", boundaries.front(), 4072., 130., "K");
    }
}

void checkResponse(int& failures, double pressurePascals, double temperatureKelvin) {
    const auto law = forsteriteLaw();
    const auto inputs = std::format("Mg2SiO4 stability {} Pa {} K", pressurePascals, temperatureKelvin);
    constexpr double pressureStep = 1.e5;
    constexpr double temperatureStep = .05;
    const auto compressed = law.evaluate(pressurePascals + pressureStep, temperatureKelvin, occupied);
    const auto expanded = law.evaluate(pressurePascals - pressureStep, temperatureKelvin, occupied);
    const auto warm = law.evaluate(pressurePascals, temperatureKelvin + temperatureStep, occupied);
    const auto cold = law.evaluate(pressurePascals, temperatureKelvin - temperatureStep, occupied);
    if (!compressed || !expanded || !warm || !cold) {
        requireSimulationCondition(failures, false, inputs.c_str());
        return;
    }
    const double expansion = (volume(warm->lower) - volume(cold->lower)) / (2. * temperatureStep);
    const double compression = (volume(expanded->lower) - volume(compressed->lower)) / (2. * pressureStep);
    const double entropyPressure = (compressed->lower.specificEntropyJoulesPerKilogramKelvin -
                                    expanded->lower.specificEntropyJoulesPerKilogramKelvin) /
                                   (2. * pressureStep);
    const double entropyTemperature =
        (warm->lower.specificEntropyJoulesPerKilogramKelvin - cold->lower.specificEntropyJoulesPerKilogramKelvin) /
        (2. * temperatureStep);
    requireSimulationNear(failures, inputs.c_str(), expansion, -entropyPressure, 1.e-15, "m3/(kg K)");
    requireSimulationCondition(failures, compression > 0. && compression * entropyTemperature > expansion * expansion,
                               inputs.c_str());
}

void checkTriplePoint(int& failures) {
    // At this pressure Clang with -ffp-contract=off gives coincident crossings on macOS arm64.
    // Fused operations can resolve them. Check the error category only for an exact tie.
    constexpr double pressurePascals = 18002464769.158749;
    const auto solids = forsterite::solidEnvelope(pressurePascals);
    const auto onset = forsterite::solidus(solids, forsterite::liquidIsobar(pressurePascals), pressurePascals);
    if (!onset || solids.count < 3) {
        requireSimulationCondition(failures, false, "Expected two mineral crossings and melting near 18.0025 GPa");
        return;
    }
    const double temperatureKelvin = solids.startsKelvin[2];
    const bool coincident = temperatureKelvin == *onset;
    const auto law = forsteriteLaw();
    const auto range = law.temperatureRange(pressurePascals, occupied);
    const auto state = law.evaluate(pressurePascals, temperatureKelvin, occupied);
    constexpr auto unsupported = ThermodynamicFailure::unsupportedState;
    const auto inputs =
        std::format("Mg2SiO4 {} Pa mineral {} K solidus {} K", pressurePascals, temperatureKelvin, *onset);
    requireSimulationCondition(failures,
                               coincident ? !range && range.error().failure == unsupported : range.has_value(),
                               (inputs + " range").c_str());
    requireSimulationCondition(failures,
                               coincident ? !state && state.error().failure == unsupported : state.has_value(),
                               (inputs + " evaluation").c_str());
}

void checkDomain(int& failures) {
    const auto law = forsteriteLaw();
    constexpr auto referencePurpose = EvaluationPurpose::condensedReference;
    const auto referenceRange = law.temperatureRange(0., referencePurpose);
    requireSimulationCondition(failures,
                               referenceRange && referenceRange->minimumTemperatureKelvin == 1000. &&
                                   referenceRange->maximumTemperatureKelvin == 3000.,
                               "0 Pa condensed reference covers 1000 to 3000 K");
    for (const double pressure : {1., 1.e5}) {
        const auto range = law.temperatureRange(pressure, referencePurpose);
        const auto state = law.evaluate(pressure, 2400., referencePurpose);
        requireSimulationCondition(failures, !range && range.error().failure == ThermodynamicFailure::invalidInput,
                                   std::format("reject reference range at {} Pa as invalid input", pressure).c_str());
        requireSimulationCondition(failures, !state && state.error().failure == ThermodynamicFailure::invalidInput,
                                   std::format("reject reference at {} Pa 2400 K as invalid input", pressure).c_str());
    }
    const auto reference = law.evaluate(0., 2163., referencePurpose);
    requireSimulationCondition(failures, reference && reference->upper,
                               "0 Pa 2163 K common condensed fusion reference");
    if (reference && reference->upper) {
        requireSimulationNear(failures, "0 Pa solid reference",
                              reference->lower.specificInternalEnergyJoulesPerKilogram, 0., 1.e-9, "J/kg");
        requireSimulationNear(failures, "0 Pa heat of fusion",
                              reference->upper->specificInternalEnergyJoulesPerKilogram, 142000. / .1406931, 1.e-8,
                              "J/kg");
    }
    for (const double pressure : {0., 10., 170.e9 + 1.}) {
        const auto invalid = law.evaluate(pressure, 2400., occupied);
        requireSimulationCondition(failures,
                                   !invalid && invalid.error().failure == ThermodynamicFailure::unsupportedState &&
                                       !law.temperatureRange(pressure, occupied),
                                   std::format("reject occupied {} Pa 2400 K", pressure).c_str());
    }
    for (const double pressure : {1000., 2000., 100000.}) {
        for (const double temperature : {2400., 2500.}) {
            const auto state = law.evaluate(pressure, temperature, occupied);
            requireSimulationCondition(failures, state && state->lower.liquidMassFraction == 1.,
                                       std::format("condensed Mg2SiO4 {} Pa {} K", pressure, temperature).c_str());
        }
    }
    for (const double pressure : {10.4, 1000., 100000., 1.e8, 170.e9}) {
        const auto range = law.temperatureRange(pressure, occupied);
        requireSimulationCondition(
            failures,
            range && law.evaluate(pressure, range->maximumTemperatureKelvin, occupied) &&
                !law.evaluate(pressure, std::nextafter(range->maximumTemperatureKelvin, 7000.), occupied) &&
                !law.evaluate(pressure, 999.99, occupied),
            std::format("temperature bounds {} Pa", pressure).c_str());
    }
    for (const double invalid :
         {-1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        requireSimulationCondition(failures,
                                   !law.evaluate(1.e5, invalid, occupied) && !law.temperatureRange(invalid, occupied),
                                   "invalid pressure or temperature");
    }
}
} // namespace

void checkForsteriteBoundaries(int& failures) {
    checkDomain(failures);
    checkTriplePoint(failures);
    checkResponse(failures, 1.e8, 1900.);
    checkResponse(failures, 1.e8, 2400.);
    checkResponse(failures, 24.e9, 2764.);
    checkResponse(failures, 99.1e9, 4300.);
    checkResponse(failures, 160.e9, 5200.);
    checkResponse(failures, 160.e9, 5900.);
    checkIsobar(failures, 1.e8, 1);
    checkIsobar(failures, 9.7e9, 1);
    checkIsobar(failures, 16.e9, 4);
    checkIsobar(failures, 20.e9, 3);
    checkIsobar(failures, 23.e9, 4);
    checkIsobar(failures, 24.e9, 2);
    checkIsobar(failures, 99.1e9, 2);
    checkIsobar(failures, 136.e9, 3);
    checkIsobar(failures, 170.e9, 2);
}
} // namespace derivean::simulation::test
