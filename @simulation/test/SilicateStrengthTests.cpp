#include "SimulationTestSupport.hpp"
#include "mantle-rheology/fn/MantleRheology.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::silicateStrength;
using planet::silicateThermalState;
using planet::supportDurationSeconds;
using planet::trialShearStressPascals;

void checkPressureEnvelope(int& failures) {
    // At 2.5 MPa cohesion it takes 97.5 MPa more to reach the cap. A 65 Pa
    // change in overburden changes the uncapped shear limit by exactly 1 Pa.
    constexpr std::array pressures{0., 1.625e9, 3.25e9, 6.3375e9 - 65., 6.3375e9, 6.3375e9 + 65., 140.e9};
    constexpr std::array expected{2.5e6, 27.5e6, 52.5e6, 1.e8 - 1., 1.e8, 1.e8, 1.e8};
    for (std::size_t index = 0; index < pressures.size(); ++index) {
        const double pressure = pressures[index];
        const auto thermal = silicateThermalState(400000., pressure).value();
        const auto response = silicateStrength(thermal, pressure, 0.).value();
        const auto context = std::format("400 K solid, {} Pa, instantaneous", pressure);
        // Fewer than seven binary64 spacings at the cap for the slope and sum.
        requireSimulationNear(failures, context.c_str(), response.shearStrengthPascals, expected[index], 1.e-7, "Pa");
        requireSimulationCondition(failures,
                                   response.tensileStrengthPascals == 1.1e6 && response.shearModulusPascals == 29.2e9 &&
                                       response.retainedShearModulusPascals == response.shearModulusPascals &&
                                       response.retainedShearStrengthPascals == response.shearStrengthPascals,
                                   context.c_str());
    }
}

void checkConnectedFraction(int& failures) {
    // At 36 GPa, from 2.8 to 4.25 MJ/kg, the mass fraction is linear in
    // energy. 3.09 MJ/kg is 20% melt, halfway to loss of connected support.
    const auto partial = silicateStrength(silicateThermalState(3.09e6, 36.e9).value(), 36.e9, 1.e9).value();
    requireSimulationCondition(failures,
                               partial.shearModulusPascals == 14.6e9 && partial.shearStrengthPascals == 50.e6 &&
                                   partial.tensileStrengthPascals == 0.55e6,
                               "36 GPa, 3.09 MJ/kg, half the intact stiffness and both strength limits");
    // At 20% melt the logistic weight is 1/(1+exp(8/3)). In 80-digit
    // decimal arithmetic this gives 3.2041224879449776e19 Pa s. Allow
    // 1e-13 of the load scale for interpolation and transcendental roundoff.
    requireSimulationNear(failures, "20% melt at 36 GPa, limit held for 1e9 s", partial.retainedShearStrengthPascals,
                          31701374.06315139, 5.e-6, "Pa");
    requireSimulationNear(failures, "20% melt at 36 GPa, modulus after 1e9 s", partial.retainedShearModulusPascals,
                          9256801226.440205, 0.00146, "Pa");
    requireSimulationNear(failures, "20% melt at 36 GPa, -1 MPa then 1e-13/s for 1e9 s",
                          trialShearStressPascals(partial, -1.e6, 1.e-13, 1.e9).value(), 538593.2959919696, 3.3e-7,
                          "Pa");
    // A one-sided change of 1e-6 in melt gives a connected fraction of
    // 2.5e-6. Allow 1e-5 Pa for rounding the two nearly equal fractions.
    const auto nearLoss = silicateStrength({3219.99895, 0.399999, 2800., 3850.}, 36.e9, 0.).value();
    requireSimulationNear(failures, "36 GPa, melt 0.399999", nearLoss.shearModulusPascals, 73000., 1.e-5, "Pa");
    const auto last = silicateStrength({3220., std::nextafter(0.4, 0.), 2800., 3850.}, 36.e9, 0.).value();
    requireSimulationCondition(failures,
                               last.shearModulusPascals > 0. && last.shearModulusPascals < 5.e-6 &&
                                   last.shearStrengthPascals > 0. && last.tensileStrengthPascals > 0.,
                               "36 GPa, last representable melt fraction below 0.4 still carries load");

    for (const double fraction : {0., 0.2, 0.4, std::nextafter(0.4, 1.), 1.}) {
        const double temperature = 2800. + 1050. * fraction;
        const auto context = std::format("36 GPa, {} K, melt {}", temperature, fraction);
        const auto response = silicateStrength({temperature, fraction, 2800., 3850.}, 36.e9).value();
        const auto flow = planet::mantleResponse(temperature, fraction, 3000., 4000., 10., 2800.).value();
        const double viscosity = response.dynamicViscosityPascalSeconds;
        requireSimulationCondition(
            failures, viscosity == flow.dynamicViscosityPascalSeconds && viscosity > 0. && std::isfinite(viscosity),
            (context + " identical flow viscosity").c_str());
        if (fraction >= 0.4) {
            requireSimulationCondition(failures, response == planet::SilicateStrength{viscosity},
                                       (context + " zero elastic support and strength").c_str());
            requireSimulationCondition(failures,
                                       trialShearStressPascals(response, 1.e6, 0., 1.) == 0. &&
                                           trialShearStressPascals(response, 1.e6, -0.5, 1.) == -0.5 * viscosity,
                                       (context + " instantaneous Newtonian stress with no memory").c_str());
        }
    }
}

void checkReheating(int& failures) {
    // Independent 45- and 80-digit decimal evaluations: weight from a logistic
    // function, viscosity from natural logs. Allow 1e-12 relative for amplification
    // of viscosity rounding through up to 27 relaxation times.
    constexpr std::array temperatures{400., 700., 1000.};
    constexpr std::array residuals{477757.41717380577, 3373.6447945155868, 3.8257401595310825e-6};
    for (std::size_t index = 0; index < temperatures.size(); ++index) {
        const double temperature = temperatures[index];
        const auto response = silicateStrength(silicateThermalState(1000. * temperature, 0.).value(), 0.).value();
        const auto context = std::format("{} K, 0 Pa overburden, strain held for 100000 Julian years", temperature);
        const double stress = trialShearStressPascals(response, 1.e6, 0., supportDurationSeconds).value();
        const double expected = residuals[index];
        requireSimulationNear(failures, context.c_str(), stress, expected, expected * 1.e-12, "Pa");
        requireSimulationNear(failures, (context + " retained limit").c_str(), response.retainedShearStrengthPascals,
                              2.5 * expected, 2.5e-12 * expected, "Pa");
        requireSimulationNear(failures, (context + " retained modulus").c_str(), response.retainedShearModulusPascals,
                              29200. * expected, 29200.e-12 * expected, "Pa");
    }

    const auto surface = [](double energy) {
        return silicateStrength(silicateThermalState(energy, 0.).value(), 0.).value();
    };
    const auto liquid = surface(2.5e6);
    const auto cooled = surface(4.e5);
    const auto reheated = surface(1.e6);
    requireSimulationCondition(failures,
                               liquid.shearModulusPascals == 0. && cooled.shearModulusPascals > 0. &&
                                   cooled.shearModulusPascals == reheated.shearModulusPascals &&
                                   cooled.retainedShearModulusPascals > reheated.retainedShearModulusPascals &&
                                   surface(2.5e6) == liquid && surface(4.e5) == cooled,
                               "Surface cycle 2.5, 0.4, 1, 2.5, 0.4 MJ/kg is reversible");
}

void checkShearLoading(int& failures) {
    const auto rock = silicateStrength(silicateThermalState(400000., 0.).value(), 0.).value();
    const double viscosity = rock.dynamicViscosityPascalSeconds;
    const double relaxationSeconds = viscosity / rock.shearModulusPascals;
    // At constant engineering rate, the difference from steady stress decays
    // by a factor e in one relaxation time. For a reversal from +1.25 MPa
    // toward -1 MPa the answer is (2.25/e - 1) MPa. Allow roundoff on the
    // scale of the initial stress, including cancellation during reversal.
    const double rate = -1.e6 / viscosity;
    const auto trial = [&](double initial, double duration) {
        return trialShearStressPascals(rock, initial, rate, duration).value();
    };
    requireSimulationNear(failures, "400 K, 0 Pa, stress reversal after one relaxation time",
                          trial(1.25e6, relaxationSeconds), -172271.25736425478, 3.e-9, "Pa");
    const double first = trial(1.25e6, 0.25 * relaxationSeconds);
    requireSimulationNear(failures, "400 K, 0 Pa, reversal split 1:3", trial(first, 0.75 * relaxationSeconds),
                          -172271.25736425478, 3.e-9, "Pa");
    requireSimulationCondition(failures, trial(1.25e6, 0.) == 1.25e6, "Zero time preserves stored elastic stress");
    // Over 1e-6 s, relaxation changes the elastic increment by less than
    // 2e-19 relative. A subtraction from unity would lose the entire load.
    requireSimulationNear(failures, "400 K, 1e-3/s for 1e-6 s from rest",
                          trialShearStressPascals(rock, 0., 1.e-3, 1.e-6).value(), 29.2, 4.e-14, "Pa");
    requireSimulationNear(failures, "400 K, 100 relaxation times, uncapped trial beyond shear limit",
                          trialShearStressPascals(rock, -1.e6, 5.e6 / viscosity, 100. * relaxationSeconds).value(),
                          5.e6, 3.e-9, "Pa");
}

void checkInvalidInputs(int& failures) {
    const auto sample = silicateThermalState(400000., 0.).value();
    const auto rock = silicateStrength(sample, 0.).value();
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (const double invalid : {-1., infinity, -infinity, std::numeric_limits<double>::quiet_NaN()}) {
        const auto context = std::format("Reject {} for thermal inputs, overburden and time", invalid);
        requireSimulationCondition(
            failures,
            !silicateStrength(sample, invalid) && !silicateStrength(sample, 0., invalid) &&
                !trialShearStressPascals(rock, 0., 0., invalid) && !silicateStrength({invalid, 0., 1400., 2000.}, 0.) &&
                !silicateStrength({400., invalid, 1400., 2000.}, 0.) &&
                !silicateStrength({400., 0., invalid, 2000.}, 0.) && !silicateStrength({400., 0., 1400., invalid}, 0.),
            context.c_str());
    }
    requireSimulationCondition(failures,
                               !silicateStrength(sample, std::nextafter(140.e9, infinity)) &&
                                   !silicateStrength({400., std::nextafter(1., 2.), 1400., 2000.}, 0.) &&
                                   !silicateStrength({400., 0., 1400., 1400.}, 0.),
                               "Reject pressure, melt fraction or interval out of range");
    requireSimulationCondition(
        failures,
        !trialShearStressPascals({}, 0., 0., 1.) && !trialShearStressPascals(rock, infinity, 0., 1.) &&
            !trialShearStressPascals(rock, 0., infinity, 1.) &&
            !trialShearStressPascals(rock, 0., std::numeric_limits<double>::max(), supportDurationSeconds),
        "Reject missing viscosity, invalid stress or rate and overflow from finite rate");
}

} // namespace

int runSilicateStrengthTests() {
    int failures = 0;
    checkPressureEnvelope(failures);
    checkConnectedFraction(failures);
    checkReheating(failures);
    checkShearLoading(failures);
    checkInvalidInputs(failures);
    return failures;
}

} // namespace derivean::simulation::test
