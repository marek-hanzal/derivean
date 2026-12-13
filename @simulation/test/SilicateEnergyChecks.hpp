#pragma once

#include "SimulationTestSupport.hpp"
#include "magma/fn/ReadSilicate.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::test {

// Invert the local heat coordinate without reusing the forward phase solver.
// C = L / c = 400 K. Subtract the shell intercept from T + C f, leaving
// response * potential temperature + C * reference melt fraction.
inline double recoverPotentialEnthalpy(double temperature, double fraction, double referenceTemperature,
                                       const interior::MantleShell& shell) {
    constexpr double solidus = 1393.811, liquidus = 2014.497;
    const double response = shell.temperatureResponseToPotentialTemperature;
    const double reduced =
        temperature + 400. * fraction - shell.referenceTemperatureKelvin + response * referenceTemperature;
    const double referenceFraction =
        std::clamp((reduced - response * solidus) / (response * (liquidus - solidus) + 400.), 0., 1.);
    const double potential = (reduced - 400. * referenceFraction) / response;
    const double sensible =
        1000. * (std::min(potential, liquidus) - solidus) + 2070. * std::max(potential - liquidus, 0.);
    return sensible + 400000. * referenceFraction;
}

inline void checkSilicateEnergy(int& failures) {
    constexpr double referenceTemperature = 2600.;
    constexpr double mass = 3.75;
    for (double pressure : {0., 2.7e9, 22.5e9, 36.e9, 61.e9, 112.e9, 140.e9}) {
        const auto interval = magma::meltingInterval(pressure).value();
        // Exercise compression with a known positive slope, independent of hydrostatic integration.
        interior::MantleShell shell{};
        shell.samplePressurePascals = pressure;
        shell.referenceTemperatureKelvin = referenceTemperature + pressure * 1.5e-8;
        shell.temperatureResponseToPotentialTemperature = 1. + pressure * 4.e-12;
        bool ordered = true;
        double maximumError = 0.;
        for (int direction : {-1, 1}) {
            double previousTemperature = 0., previousFraction = 0.;
            for (int index = 0; index <= 100; ++index) {
                const double energy = -100000. + 85000. * (direction > 0 ? index : 100 - index);
                const auto state =
                    magma::readSilicate(mass, mass * energy, shell, referenceTemperature, interval).value();
                const double recovered =
                    recoverPotentialEnthalpy(state.temperatureKelvin, state.meltFraction, referenceTemperature, shell);
                maximumError = std::max(maximumError, std::abs(recovered - energy));
                if (index > 0) {
                    ordered &= direction * (state.temperatureKelvin - previousTemperature) > 0. &&
                               direction * (state.meltFraction - previousFraction) >= 0.;
                }
                previousTemperature = state.temperatureKelvin;
                previousFraction = state.meltFraction;
            }
        }
        // Roundoff from the affine transforms of temperatures up to 10,000 K.
        requireSimulationNear(failures, "Recover potential enthalpy", maximumError, 0., 2.e-8, "J/kg");
        requireSimulationCondition(failures, ordered, "Heating and cooling preserve temperature and fraction order");
        for (double fraction : {0., .5, 1.}) {
            const double target = std::lerp(interval.solidusKelvin, interval.liquidusKelvin, fraction);
            const double energy = recoverPotentialEnthalpy(target, fraction, referenceTemperature, shell);
            const auto state = magma::readSilicate(mass, mass * energy, shell, referenceTemperature, interval).value();
            requireSimulationNear(failures, "Transition temperature", state.temperatureKelvin, target, 1.e-9, "K");
            requireSimulationNear(failures, "Local melt mass fraction", state.meltFraction, fraction, 1.e-12, "1");
        }
    }
}

} // namespace derivean::simulation::test
