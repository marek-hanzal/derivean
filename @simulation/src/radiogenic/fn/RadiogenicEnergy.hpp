#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {

// McDonough, Šrámek & Wipperfurth (2020), Table 3. Use deposited
// heat including the chains, excluding escaping neutrino energy.
[[nodiscard]] inline double radiogenicJoulesPerKilogram(time::SimulationClock start, double seconds) noexcept {
    struct Source {
        double halfLifeBillionYears;
        double presentMassFraction;
        double microwattsPerKilogram;
    };

    constexpr std::array sources{
        Source{4.4683, 1.99e-8, 94.936}, Source{0.70348, 1.44e-10, 561.65}, // Uranium-238 and -235.
        Source{14.1, 7.54e-8, 26.180},   Source{1.262, 3.276e-8, 29.029},   // Thorium-232, potassium-40.
        Source{49.61, 1.67e-7, 0.04082}, Source{106.3, 6.09e-8, 0.3073},    // Rubidium-87, samarium-147.
    };
    const double lookback = time::computeSimulationClockDifferenceSeconds(chronology::planetGenerationEnd, start);
    double specificEnergy = 0.;
    for (const auto& source : sources) {
        const double decayPerSecond =
            std::numbers::ln2 / (source.halfLifeBillionYears * 1.e9 * chronology::secondsPerJulianYear);
        const double power =
            source.presentMassFraction * source.microwattsPerKilogram * 1.e-6 * std::exp(decayPerSecond * lookback);
        const double extent = decayPerSecond * seconds;
        // Exact exponential integral at fixed reference mass, including its limit for short steps.
        specificEnergy += power * seconds * (extent == 0. ? 1. : -std::expm1(-extent) / extent);
    }
    return specificEnergy;
}

} // namespace derivean::simulation::planet
