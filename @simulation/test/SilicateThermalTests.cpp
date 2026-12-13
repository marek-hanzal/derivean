#include "SimulationTestSupport.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::silicateThermalState;

// The reference values below are rounded to 1e-10 K or better. The
// uncertainty in the physical measurements is much greater (see credits).
struct PhaseLimits {
    double pressureGigapascals;
    double solidusKelvin;
    double liquidusKelvin;
};

constexpr std::array limits{
    PhaseLimits{0., 1393.81061, 2014.497},
    PhaseLimits{2.7, 1715.163949634, 2112.96222},
    PhaseLimits{5., 1958.3307858493, 2191.412},
    PhaseLimits{10., 2200.1581862677, 2344.727},
    PhaseLimits{22.5, 2445.170970592, 2624.7645},
    PhaseLimits{24.5, 2497.738234208, 2806.2808703704},
    PhaseLimits{36., 2800., 3850.},
    PhaseLimits{61., 3050., 4200.},
    PhaseLimits{112., 3828.7837837838, 4914.},
    PhaseLimits{135., 4180., 5236.},
    PhaseLimits{140., 4256.3513513514, 5306.},
};

void checkPhaseLimits(int& failures) {
    for (const auto& reference : limits) {
        const double pressure = reference.pressureGigapascals * 1.e9;
        // Hold the middle of the two-phase interval at fixed energy while
        // varying pressure through a join. Even at 140 K/GPa, a 1 Pa
        // perturbation changes either limit by at most 1.4e-7 K.
        const double midpoint = (reference.solidusKelvin + reference.liquidusKelvin) / 2.;
        const double energy = 1000. * midpoint + 200'000.;
        for (const double offset : {-1., 0., 1.}) {
            if (pressure + offset < 0. || pressure + offset > 140.e9) {
                continue;
            }
            const auto context = std::format("Silicate at {} Pa, {} J/kg", pressure + offset, energy);
            const auto reading = silicateThermalState(energy, pressure + offset);
            if (!reading) {
                requireSimulationCondition(failures, false, context.c_str());
                continue;
            }
            const double tolerance = offset == 0. ? 1.e-10 : 1.41e-7;
            requireSimulationNear(failures, (context + " solidus").c_str(), reading->solidusKelvin,
                                  reference.solidusKelvin, tolerance, "K");
            requireSimulationNear(failures, (context + " liquidus").c_str(), reading->liquidusKelvin,
                                  reference.liquidusKelvin, tolerance, "K");
            requireSimulationNear(failures, (context + " temperature").c_str(), reading->temperatureKelvin, midpoint,
                                  tolerance, "K");
            // Latent heat alone accounts for 400 K of the energy interval.
            requireSimulationNear(failures, (context + " melt").c_str(), reading->meltMassFraction, 0.5,
                                  tolerance / 400., "kg/kg");
        }
    }
}

void checkHeatingAndCooling(int& failures) {
    // At 36 GPa, the two-phase interval costs 1.05 MJ/kg sensible
    // and 0.40 MJ/kg latent. The halfway point is 3.525 MJ/kg.
    constexpr std::array energies{0., 2.7e6, 2.8e6, 3.525e6, 4.25e6, 4.35e6};
    constexpr std::array temperatures{0., 2700., 2800., 3325., 3850., 3950.};
    constexpr std::array fractions{0., 0., 0., 0.5, 1., 1.};
    for (const bool heating : {true, false}) {
        for (std::size_t step = 0; step < energies.size(); ++step) {
            const auto index = heating ? step : energies.size() - 1 - step;
            const auto context = std::format("{} at 36 GPa, {} J/kg", heating ? "Heating" : "Cooling", energies[index]);
            const auto state = silicateThermalState(energies[index], 36.e9).value();
            const auto exact = [&](double actual, double expected, const char* unit) {
                const auto details =
                    std::format("{} | expected {} {}, actual {} {}", context, expected, unit, actual, unit);
                requireSimulationCondition(failures, actual == expected, details.c_str());
            };
            exact(state.temperatureKelvin, temperatures[index], "K");
            exact(state.meltMassFraction, fractions[index], "kg/kg");
            exact(1000. * state.temperatureKelvin + 400'000. * state.meltMassFraction, energies[index], "J/kg");
        }
    }
    const auto melt = [](double energy) {
        return silicateThermalState(energy, 36.e9)->meltMassFraction;
    };
    requireSimulationCondition(failures,
                               melt(std::nextafter(2.8e6, 0.)) == 0. && melt(std::nextafter(2.8e6, 3.e6)) > 0. &&
                                   melt(std::nextafter(4.25e6, 4.e6)) < 1. && melt(std::nextafter(4.25e6, 5.e6)) == 1.,
                               "One representable energy step on both sides of 2.8 and 4.25 MJ/kg at 36 GPa");
    requireSimulationCondition(failures,
                               silicateThermalState(3.525e6, 0.)->meltMassFraction == 1. &&
                                   silicateThermalState(3.525e6, 112.e9)->meltMassFraction == 0.,
                               "Same 3.525 MJ/kg liquid at 0 Pa and solid at 112 GPa");
}

} // namespace

int runSilicateThermalTests() {
    int failures = 0;
    checkPhaseLimits(failures);
    checkHeatingAndCooling(failures);
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
    for (const auto invalid : {-1., infinity, -infinity, undefined}) {
        requireSimulationCondition(failures,
                                   !silicateThermalState(4.e6, invalid) && !silicateThermalState(invalid, 1.e9),
                                   "Reject negative or nonfinite pressure and energy");
    }
    requireSimulationCondition(failures, !silicateThermalState(4.e6, std::nextafter(140.e9, infinity)),
                               "Do not extrapolate beyond 140 GPa");
    return failures;
}

} // namespace derivean::simulation::test
