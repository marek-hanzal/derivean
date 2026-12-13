#pragma once

#include "mantle-flow/schema/MantleResponse.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline std::optional<double> silicateViscosityPascalSeconds(double temperatureKelvin,
                                                                          double meltMassFraction,
                                                                          double solidusKelvin) noexcept {
    if (!(solidusKelvin > 0. && std::isfinite(solidusKelvin) && temperatureKelvin >= 0. &&
          std::isfinite(temperatureKelvin) && meltMassFraction >= 0. && meltMassFraction <= 1.)) {
        return {};
    }

    // Bower, Sanan & Wolf (2018), equations 10, 14–15 and Table 2.
    // Keep the finite tails. Replace the liquid endpoint with the peridotite
    // estimate of Huang et al. (2024), section 4, Figure 3b. Both logs use Pa s.
    const auto atFraction = [](double fraction) {
        const double weight = 0.5 * (1. + std::tanh((fraction - 0.4) / 0.15));
        return std::pair{std::pow(10., std::lerp(21., -2., weight)), 1. - weight};
    };
    static const auto solid = atFraction(0.);
    static const auto liquid = atFraction(1.);
    const auto [baseViscosity, solidWeight] = meltMassFraction == 0.   ? solid
                                              : meltMassFraction == 1. ? liquid
                                                                       : atFraction(meltMassFraction);
    // Foley & Becker (2009), equation 5. Below onset, scale the
    // temperature by the local solidus. Above onset use melt weakening.
    double viscosity = baseViscosity;
    if (temperatureKelvin < solidusKelvin) {
        const double relative = temperatureKelvin / solidusKelvin;
        const double logStrength = 18.43 * (1. / (1. + relative) - 0.5);
        viscosity *= std::exp(solidWeight * logStrength);
    }
    return viscosity;
}

// The reference is the mass-weighted temperature at this depth. Gravity is
// a magnitude. Positive buoyancy points away from the centre of the planet.
[[nodiscard]] inline std::optional<MantleResponse> mantleResponse(double temperatureKelvin, double meltMassFraction,
                                                                  double referenceTemperatureKelvin,
                                                                  double referenceDensityKilogramsPerCubicMeter,
                                                                  double gravityMetersPerSecondSquared,
                                                                  double solidusKelvin) noexcept {
    if (!(referenceTemperatureKelvin >= 0. && referenceDensityKilogramsPerCubicMeter > 0. &&
          gravityMetersPerSecondSquared >= 0.)) {
        return {};
    }

    // Foley & Becker (2009), section 2.1, Boussinesq forcing only. Hold
    // Lebrun et al. (2013), B13 at its zero-pressure value. Fusion in the
    // dry silicate model changes no volume. Keep small anomalies before rounding density.
    constexpr double expansivityPerKelvin = 3.e-5;
    const double densityDeficitFraction = expansivityPerKelvin * (temperatureKelvin - referenceTemperatureKelvin);
    const double density = referenceDensityKilogramsPerCubicMeter * (1. - densityDeficitFraction);
    const double buoyancy = gravityMetersPerSecondSquared * densityDeficitFraction;
    if (!(density > 0.) || !std::isfinite(density) || !std::isfinite(buoyancy)) {
        return {};
    }

    const auto viscosity = silicateViscosityPascalSeconds(temperatureKelvin, meltMassFraction, solidusKelvin);
    if (!viscosity) {
        return {};
    }
    return MantleResponse{density, buoyancy, *viscosity, expansivityPerKelvin};
}

} // namespace derivean::simulation::planet
