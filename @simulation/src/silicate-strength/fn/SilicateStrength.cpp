#include "silicate-strength/fn/SilicateStrength.hpp"

#include "mantle-rheology/fn/MantleRheology.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

// Schultz (1994), Table 1, docs/credits.md. Use rock-mass range midpoints for
// macroscopic failure, even though elastic strain acts on intact crystals.
constexpr double tensileStrengthPascals = (0.2e6 + 2.e6) / 2.;
constexpr double cohesionPascals = (1.e6 + 4.e6) / 2.;

// Foley & Becker (2009), section 2.1, equation 6. Approximate their 150 km
// gradient scale by the reference planet's overburden there (6.435 GPa).
// The cap is a game choice in their constant-yield range, not a measured limit.
constexpr double ductileLimitPascals = 100.e6;
constexpr double pressureSlope = ductileLimitPascals / 6.5e9;

} // namespace

std::optional<SilicateStrength> silicateStrength(const SilicateThermalState& thermal, double pressurePascals,
                                                 double durationSeconds) noexcept {
    if (!(pressurePascals >= 0. && pressurePascals <= 140.e9 && durationSeconds >= 0. &&
          std::isfinite(durationSeconds) && thermal.liquidusKelvin > thermal.solidusKelvin &&
          std::isfinite(thermal.liquidusKelvin))) {
        return {};
    }
    const auto viscosity =
        silicateViscosityPascalSeconds(thermal.temperatureKelvin, thermal.meltMassFraction, thermal.solidusKelvin);
    if (!viscosity) {
        return {};
    }

    // Approximate connected cross section by the crystal excess above the
    // viscosity transition of Monteux et al. (2016), section 3.1. No hysteresis.
    constexpr double disconnectionMeltFraction = 0.4;
    const double connected =
        std::max(0., disconnectionMeltFraction - thermal.meltMassFraction) / disconnectionMeltFraction;
    const double modulus = intactShearModulusPascals * connected;
    const double shear = std::min(cohesionPascals + pressureSlope * pressurePascals, ductileLimitPascals) * connected;

    // Head et al. (2019), Table 1, Maxwell relaxation at fixed strain.
    // The retained strength is the stress left after starting at the shear limit.
    const double retained = std::exp(-(modulus / *viscosity) * durationSeconds);
    return SilicateStrength{*viscosity,         modulus,         tensileStrengthPascals * connected, shear,
                            modulus * retained, shear * retained};
}

std::optional<double> trialShearStressPascals(const SilicateStrength& strength, double initialStressPascals,
                                              double shearStrainRatePerSecond, double durationSeconds) noexcept {
    const double modulus = strength.shearModulusPascals;
    const double viscosity = strength.dynamicViscosityPascalSeconds;
    if (!(modulus >= 0. && std::isfinite(modulus) && viscosity > 0. && std::isfinite(viscosity) &&
          std::isfinite(initialStressPascals) && std::isfinite(shearStrainRatePerSecond) && durationSeconds >= 0. &&
          std::isfinite(durationSeconds))) {
        return {};
    }

    // Integrate the Maxwell equation at constant rate. expm1 preserves the
    // elastic increment for steps much shorter than the relaxation time.
    double stress = 0.;
    if (modulus > 0.) {
        const double elapsedRelaxationTimes = (modulus / viscosity) * durationSeconds;
        stress = std::fma(-std::expm1(-elapsedRelaxationTimes) * viscosity, shearStrainRatePerSecond,
                          initialStressPascals * std::exp(-elapsedRelaxationTimes));
    } else {
        stress = viscosity * shearStrainRatePerSecond;
    }
    if (!std::isfinite(stress)) {
        return {};
    }
    return stress;
}

} // namespace derivean::simulation::planet
