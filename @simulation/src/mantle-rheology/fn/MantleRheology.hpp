#pragma once

#include "mantle-flow/schema/MantleResponse.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// The reference is the mass-weighted temperature at this depth. Gravity is
// a magnitude. Positive buoyancy points away from the centre of the planet.
[[nodiscard]] inline std::optional<MantleResponse> mantleResponse(double temperatureKelvin, double meltMassFraction,
                                                                  double referenceTemperatureKelvin,
                                                                  double referenceDensityKilogramsPerCubicMeter,
                                                                  double gravityMetersPerSecondSquared,
                                                                  double solidusKelvin) noexcept {
    if (!(solidusKelvin > 0. && std::isfinite(solidusKelvin) && temperatureKelvin >= 0. &&
          referenceTemperatureKelvin >= 0. && meltMassFraction >= 0. && meltMassFraction <= 1. &&
          referenceDensityKilogramsPerCubicMeter > 0. && gravityMetersPerSecondSquared >= 0.)) {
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

    // Bower, Sanan & Wolf (2018), equations 10, 14–15 and Table 2.
    // Keep the finite tails. Replace the liquid endpoint with the peridotite
    // estimate of Huang et al. (2024), section 4, Figure 3b. Both logs use Pa s.
    const double liquidWeight = 0.5 * (1. + std::tanh((meltMassFraction - 0.4) / 0.15));
    // Foley & Becker (2009), equation 5. Below onset, scale the
    // temperature by the local solidus. Above onset use melt weakening.
    const double relative = std::min(1., temperatureKelvin / solidusKelvin);
    const double logStrength = 18.43 * (1. / (1. + relative) - 0.5);
    const double viscosity =
        std::pow(10., std::lerp(21., -2., liquidWeight)) * std::exp((1. - liquidWeight) * logStrength);
    return MantleResponse{density, buoyancy, viscosity, expansivityPerKelvin};
}

} // namespace derivean::simulation::planet
