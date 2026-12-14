#pragma once

#include "thermal-limits/CheckMixtureSample.hpp"

#include <utility>

namespace derivean::simulation::test::thermalLimits {
inline void checkReferenceContinuity(int& failures, double ironFraction, const ThermodynamicState& reference,
                                     const ThermodynamicState& occupied) {
    // For 1 kg on the formal liquid branch at fixed T from 0 Pa, dG = dH - T dS = V dp.
    // Positive compressibility bounds the integral by the endpoint volumes times pressure (docs/mixture.md).
    // Maxwell gives dS = -alpha V dp. Assume |alpha T| <= 1 as in docs/thermal-limits.md.
    const double temperatureKelvin = reference.temperatureKelvin;
    const double minimumGibbsChange = occupied.pressurePascals * occupied.volumeCubicMeters;
    const double maximumGibbsChange = occupied.pressurePascals * reference.volumeCubicMeters;
    const double entropyChange =
        occupied.specificEntropyJoulesPerKilogramKelvin - reference.specificEntropyJoulesPerKilogramKelvin;
    const double enthalpyChange = occupied.internalEnergyJoules - reference.internalEnergyJoules +
                                  occupied.pressurePascals * occupied.volumeCubicMeters;
    const auto inputs =
        std::format("Fe {} kg in 1 kg, {} K, 0 to {} Pa", ironFraction, temperatureKelvin, occupied.pressurePascals);
    const double entropyLimit = maximumGibbsChange / temperatureKelvin;
    requireSimulationCondition(failures, std::abs(entropyChange) <= entropyLimit,
                               std::format("{} | expected absolute entropy change <= {} J/(kg K), change {} J/(kg K)",
                                           inputs, entropyLimit, entropyChange)
                                   .c_str());
    const double minimumEnthalpyChange = minimumGibbsChange + temperatureKelvin * entropyChange;
    const double maximumEnthalpyChange = maximumGibbsChange + temperatureKelvin * entropyChange;
    requireSimulationCondition(failures,
                               minimumEnthalpyChange <= enthalpyChange && enthalpyChange <= maximumEnthalpyChange,
                               std::format("{} | expected enthalpy change in [{}, {}] J, actual {} J", inputs,
                                           minimumEnthalpyChange, maximumEnthalpyChange, enthalpyChange)
                                   .c_str());
}

inline void checkSurface(int& failures, const MaterialLaws& laws, double ironFraction) {
    const auto masses = composition(ironFraction);
    constexpr double pressurePascals = 100000;
    const auto cooler = sample(failures, laws, ironFraction, pressurePascals, 2400, EvaluationPurpose::occupiedVolume);
    const auto warmer = sample(failures, laws, ironFraction, pressurePascals, 2500, EvaluationPurpose::occupiedVolume);
    std::optional<double> initialSpecificEntropy;
    for (const double temperatureKelvin : {2400., 2500.}) {
        const auto reference =
            sample(failures, laws, ironFraction, 0, temperatureKelvin, EvaluationPurpose::condensedReference);
        char inputs[160];
        std::snprintf(inputs, sizeof(inputs), "Fe %.2f kg in 1 kg, 0 Pa, %.0f K must not become occupied matter",
                      ironFraction, temperatureKelvin);
        requireUnsupported(failures, evaluateAtPressureAndTemperature(masses, laws, 0, temperatureKelvin), inputs);
        if (reference) {
            requireSimulationCondition(failures,
                                       reference->components[0].solidMassKilograms == 0 &&
                                           reference->components[1].solidMassKilograms == 0,
                                       "0 Pa hot condensed reference must be liquid");
            const auto& occupied = temperatureKelvin == 2400 ? cooler : warmer;
            if (occupied) {
                checkReferenceContinuity(failures, ironFraction, *reference, *occupied);
            }
            if (temperatureKelvin == 2400) {
                initialSpecificEntropy = reference->specificEntropyJoulesPerKilogramKelvin;
            }
            std::snprintf(inputs, sizeof(inputs), "Fe %.2f kg in 1 kg, inverse of %.15g m^3, %.15g J (0 Pa, %.0f K)",
                          ironFraction, reference->volumeCubicMeters, reference->internalEnergyJoules,
                          temperatureKelvin);
            requireUnsupported(
                failures,
                recoverFromVolumeAndEnergy(masses, laws, reference->volumeCubicMeters, reference->internalEnergyJoules),
                inputs);
        }
    }
    if (!cooler || !warmer) {
        return;
    }
    for (const auto* state : {&*cooler, &*warmer}) {
        requireSimulationCondition(
            failures, state->components[0].solidMassKilograms == 0 && state->components[1].solidMassKilograms == 0,
            "100 kPa, 2400 and 2500 K, both constituents above fusion");
    }
    const double enthalpyChange = warmer->internalEnergyJoules - cooler->internalEnergyJoules +
                                  pressurePascals * (warmer->volumeCubicMeters - cooler->volumeCubicMeters);
    const double entropyChange =
        warmer->specificEntropyJoulesPerKilogramKelvin - cooler->specificEntropyJoulesPerKilogramKelvin;
    // At fixed pressure and composition, integrate dH = T dS with positive heat capacity.
    char comparison[256];
    std::snprintf(comparison, sizeof(comparison),
                  "Fe %.2f kg in 1 kg at 100 kPa | expected 2400 < change in H / change in S < 2500 K, "
                  "actual %.10g J / %.10g J/K",
                  ironFraction, enthalpyChange, entropyChange);
    requireSimulationCondition(
        failures, entropyChange > 0 && enthalpyChange > 2400 * entropyChange && enthalpyChange < 2500 * entropyChange,
        comparison);
    if (currentTest.verbose) {
        if (initialSpecificEntropy && entropyChange > 0) {
            const double shift = *initialSpecificEntropy - cooler->specificEntropyJoulesPerKilogramKelvin;
            std::printf("Fe %.2f kg in 1 kg | reference minus 1 bar %.9g J/(kg K), estimated loading shift %.9g K\n",
                        ironFraction, shift, 100 * shift / entropyChange);
        }
        // NIST-JANAF Fe-007 and Mg-030, tabulated 2400 to 2500 K increments, see docs/thermal-limits.md.
        const double referenceChange = ironFraction * 4602 / 0.055845 + (1 - ironFraction) * 20502 / 0.140691;
        std::printf("Fe %.2f kg in 1 kg | table %.9g J, actual %.9g J, difference %+.6g %%\n", ironFraction,
                    referenceChange, enthalpyChange, 100 * (enthalpyChange / referenceChange - 1));
    }
}

inline void checkSilicateMelting(int& failures, const MaterialLaws& laws) {
    // Presnall and Walter (1993), Table 1, run 492. Keep both probes clear of the experimental bracket.
    for (const double ironFraction : {0.30, 0.31}) {
        for (const double temperatureKelvin : {2400., 2650.}) {
            const auto state =
                sample(failures, laws, ironFraction, 9.7e9, temperatureKelvin, EvaluationPurpose::occupiedVolume);
            if (state) {
                const auto inputs = std::format("9.7 GPa, {} K, {} kg Fe in 1 kg", temperatureKelvin, ironFraction);
                requireSimulationNear(failures, inputs.c_str(), state->components[1].liquidMassKilograms,
                                      temperatureKelvin < 2523 ? 0.0 : 1 - ironFraction,
                                      32 * std::numeric_limits<double>::epsilon(), "kg liquid silicate");
            }
        }
    }
}

inline void checkSilicateHeating(int& failures, const MaterialLaws& laws) {
    // Independent isochore in docs/forsterite.md. Neither inventory comes from the production forward call.
    constexpr std::array masses{world::ComponentMass{forsteriteComponent, 1.0}};
    constexpr double volume = 0.00033426264112;
    constexpr double initialEnergy = -367945.03844;
    for (const auto& [addedEnergy, pressure, temperature] :
         {std::array{0., 100e6, 1900.}, {197500., 738047960., 2058.53680}}) {
        const double energy = initialEnergy + addedEnergy;
        const auto inputs = std::format("Mg2SiO4 1 kg, {} m^3, {} J, expected solid at {} Pa and {} K", volume, energy,
                                        pressure, temperature);
        const auto result = recoverFromVolumeAndEnergy(masses, laws, volume, energy);
        if (!result) {
            requireSimulationCondition(failures, false,
                                       (inputs + " | recovery failed: " + result.error().reason).c_str());
            continue;
        }
        // Half a final decimal in V and U (5e-15 m^3 and 5e-6 J) propagates through the local inverse
        // to <1.3 Pa and <4e-8 K. The heated reference itself is rounded to 1 Pa and 1e-5 K.
        requireSimulationNear(failures, inputs.c_str(), result->pressurePascals, pressure, 2.0, "Pa");
        requireSimulationNear(failures, inputs.c_str(), result->temperatureKelvin, temperature,
                              addedEnergy == 0 ? 5e-8 : 5.1e-6, "K");
        requireSimulationCondition(failures,
                                   result->volumeCubicMeters == volume && result->internalEnergyJoules == energy &&
                                       result->purpose == EvaluationPurpose::occupiedVolume &&
                                       result->components.size() == 1 &&
                                       result->components.front().component == forsteriteComponent &&
                                       result->components.front().solidMassKilograms == 1 &&
                                       result->components.front().liquidMassKilograms == 0 &&
                                       result->components.front().liquidVolumeCubicMeters == 0,
                                   inputs.c_str());
        if (result->components.size() == 1) {
            requireSimulationNear(failures, inputs.c_str(), result->components.front().solidVolumeCubicMeters, volume,
                                  32 * std::numeric_limits<double>::epsilon() * volume, "m^3 solid");
        }
    }
}

// Jackson et al. (2013), Table 1, corrected pressures. The observations test the Fe branch alone.
// Log the discrepancy separately from the numerical mixture checks. See docs/thermal-limits.md.
inline void compareIronMelting(int& failures, const ComponentLaw& law) {
    for (const auto& [pressurePascals, measuredKelvin, uncertaintyKelvin] :
         {std::array{20e9, 2210., 125.}, {37e9, 2500., 115.}, {50e9, 2650., 110.}, {82e9, 3025., 115.}}) {
        const auto range = law.temperatureRange(pressurePascals, EvaluationPurpose::occupiedVolume);
        const auto inputs = std::format("Fe at {} Pa, occupied volume", pressurePascals);
        requireSimulationCondition(failures, range.has_value(), (inputs + " | expected a temperature range").c_str());
        if (!range) {
            std::fprintf(stderr, "%s\n", range.error().reason.c_str());
            continue;
        }
        bool foundMelting = false;
        for (double temperatureKelvin : range->transitionTemperaturesKelvin) {
            const auto iron = law.evaluate(pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume);
            if (!iron) {
                requireSimulationCondition(
                    failures, false,
                    std::format("{}, {} K | {}", inputs, temperatureKelvin, iron.error().reason).c_str());
                continue;
            }
            if (iron->upper && iron->upper->liquidMassFraction > iron->lower.liquidMassFraction) {
                foundMelting = true;
                if (currentTest.verbose || std::abs(temperatureKelvin - measuredKelvin) > uncertaintyKelvin) {
                    std::printf("[COMPARISON] Fe %.9g Pa, measured %.0f +/- %.0f K, model %.6f K, difference %+.6f K\n",
                                pressurePascals, measuredKelvin, uncertaintyKelvin, temperatureKelvin,
                                temperatureKelvin - measuredKelvin);
                }
            }
        }
        requireSimulationCondition(failures, foundMelting, (inputs + " | expected a jump in liquid mass").c_str());
    }
}

inline void surveyPressures(int& failures, const MaterialLaws& laws) {
    constexpr std::array<std::pair<double, double>, 7> probes{
        {{5e9, 2600.}, {10e9, 2700.}, {20e9, 3000.}, {25e9, 3100.}, {50e9, 3500.}, {100e9, 4200.}, {150e9, 5000.}}};
    // Both components are outside their pressure domains. Never attempt recovery with invented V or U.
    for (const auto& law : laws) {
        const auto outside = law.evaluate(250e9, 6000, EvaluationPurpose::occupiedVolume);
        const auto inputs = std::format("Component {}, 250 GPa, 6000 K must be unsupported", law.component);
        requireSimulationCondition(failures,
                                   !outside && outside.error().failure == ThermodynamicFailure::unsupportedState &&
                                       !outside.error().reason.empty(),
                                   inputs.c_str());
    }
    for (const double ironFraction : {0.30, 0.31}) {
        for (const auto& [pressurePascals, temperatureKelvin] : probes) {
            sample(failures, laws, ironFraction, pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume);
        }
        const auto inputs = std::format("Uncovered: {} kg Fe in 1 kg, 250 GPa, 6000 K", ironFraction);
        requireUnsupported(failures, evaluateAtPressureAndTemperature(composition(ironFraction), laws, 250e9, 6000),
                           inputs.c_str());
    }
}
} // namespace derivean::simulation::test::thermalLimits

namespace derivean::simulation::test {
inline int runThermalLimitsTests() {
    using namespace thermalLimits;
    int failures = 0;
    const MaterialLaws laws{ironLaw(), forsteriteLaw()};
    checkSurface(failures, laws, 0.30);
    checkSurface(failures, laws, 0.31);
    // Pure-phase pressures from docs/thermal-limits.md. These do not prescribe a mixture vapor pressure.
    requireUnsupported(failures, evaluateAtPressureAndTemperature(composition(1), laws, 1000, 2400),
                       "Fe, 1000 Pa, 2400 K");
    requireUnsupported(failures, evaluateAtPressureAndTemperature(composition(1), laws, 2000, 2500),
                       "Fe, 2000 Pa, 2500 K");
    requireUnsupported(failures, evaluateAtPressureAndTemperature(composition(1), laws, 100000, 3300),
                       "Fe, 1 bar, 3300 K");
    requireUnsupported(failures, evaluateAtPressureAndTemperature(composition(0), laws, 1, 2400),
                       "Mg2SiO4, 1 Pa, 2400 K");
    requireUnsupported(failures, evaluateAtPressureAndTemperature(composition(0.30), laws, 1, 2400),
                       "30/70, 1 Pa, 2400 K");
    checkSilicateMelting(failures, laws);
    checkSilicateHeating(failures, laws);
    compareIronMelting(failures, laws[0]);
    surveyPressures(failures, laws);
    return failures;
}
} // namespace derivean::simulation::test
