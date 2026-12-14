#pragma once

#include "thermal-limits/CheckMixtureSample.hpp"

#include <utility>

namespace derivean::simulation::test::thermalLimits {
inline void checkSurface(int& failures, const MaterialLaws& laws, double ironFraction) {
    const auto masses = composition(ironFraction);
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
    constexpr double pressurePascals = 100000;
    const auto cooler = sample(failures, laws, ironFraction, pressurePascals, 2400, EvaluationPurpose::occupiedVolume);
    const auto warmer = sample(failures, laws, ironFraction, pressurePascals, 2500, EvaluationPurpose::occupiedVolume);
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
    for (const double temperatureKelvin : {2400., 2650.}) {
        const auto state = sample(failures, laws, 0.30, 9.7e9, temperatureKelvin, EvaluationPurpose::occupiedVolume);
        if (state) {
            requireSimulationNear(failures, "9.7 GPa, 30/70, 1 kg, silicate either side of 2523 K",
                                  state->components[1].liquidMassKilograms, temperatureKelvin < 2523 ? 0.0 : 0.7,
                                  32 * std::numeric_limits<double>::epsilon(), "kg liquid silicate");
        }
    }
}

// Jackson et al. (2013), Table 1, corrected pressures. The observations test the Fe branch alone.
// Log the discrepancy separately from the numerical mixture checks. See docs/thermal-limits.md.
inline void compareIronMelting(int& failures, const ComponentLaw& law) {
    for (const auto& [pressurePascals, measuredKelvin, uncertaintyKelvin] :
         {std::array{20e9, 2210., 125.}, {37e9, 2500., 115.}, {50e9, 2650., 110.}, {82e9, 3025., 115.}}) {
        const auto range = law.temperatureRange(pressurePascals, EvaluationPurpose::occupiedVolume);
        bool foundMelting = false;
        if (!range) {
            requireSimulationCondition(failures, range.error().failure == ThermodynamicFailure::unsupportedState,
                                       range.error().reason.c_str());
        } else {
            for (double temperatureKelvin : range->transitionTemperaturesKelvin) {
                const auto iron = law.evaluate(pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume);
                if (!iron) {
                    requireSimulationCondition(failures, false, iron.error().reason.c_str());
                    continue;
                }
                if (iron->upper && iron->upper->liquidMassFraction > iron->lower.liquidMassFraction) {
                    foundMelting = true;
                    if (currentTest.verbose || std::abs(temperatureKelvin - measuredKelvin) > uncertaintyKelvin) {
                        std::printf(
                            "[COMPARISON] Fe %.9g Pa, measured %.0f +/- %.0f K, model %.6f K, difference %+.6f K\n",
                            pressurePascals, measuredKelvin, uncertaintyKelvin, temperatureKelvin,
                            temperatureKelvin - measuredKelvin);
                    }
                }
            }
        }
        if (!foundMelting) {
            std::printf("[UNCOVERED] Fe melting at %.9g Pa | %s\n", pressurePascals,
                        range ? "No resolved jump in liquid mass" : range.error().reason.c_str());
        }
    }
}

inline void surveyPressures(int& failures, const MaterialLaws& laws) {
    constexpr std::array<std::pair<double, double>, 8> probes{{{5e9, 2600.},
                                                               {10e9, 2700.},
                                                               {20e9, 3000.},
                                                               {25e9, 3100.},
                                                               {50e9, 3500.},
                                                               {100e9, 4200.},
                                                               {150e9, 5000.},
                                                               {250e9, 6000.}}};
    for (const auto& [pressurePascals, temperatureKelvin] : probes) {
        for (const double ironFraction : {0.30, 0.31}) {
            sample(failures, laws, ironFraction, pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume,
                   false);
        }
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
    compareIronMelting(failures, laws[0]);
    surveyPressures(failures, laws);
    return failures;
}
} // namespace derivean::simulation::test
