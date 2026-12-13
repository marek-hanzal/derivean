#include "silicate-thermal/fn/SilicateThermalState.hpp"

#include "silicate-thermal/constant/SilicateEnergy.hpp"

#include <cmath>

namespace derivean::simulation::planet {
namespace {

double shallowSolidusKelvin(double pressureGigapascals) {
    // Hirschmann (2000), Table 2, Recommended Fit. Use the complete
    // coefficient set from this column, including the quadratic term.
    return 1120.66061 + 273.15 + pressureGigapascals * (132.899012 - 5.1404654 * pressureGigapascals);
}

double mantleSolidusKelvin(double pressureGigapascals) {
    // Herzberg et al. (2000), KLB-1, natural logarithm of pressure in GPa.
    return 1086. + 273.15 - 5.7 * pressureGigapascals + 390. * std::log(pressureGigapascals);
}

double solidusKelvin(double pressureGigapascals) {
    if (pressureGigapascals <= 2.7) {
        return shallowSolidusKelvin(pressureGigapascals);
    }
    // Bridge to the first pressure in the Herzberg experimental series.
    if (pressureGigapascals < 5.) {
        return std::lerp(shallowSolidusKelvin(2.7), mantleSolidusKelvin(5.), (pressureGigapascals - 2.7) / (5. - 2.7));
    }
    if (pressureGigapascals <= 22.5) {
        return mantleSolidusKelvin(pressureGigapascals);
    }
    // Fiquet et al. (2010), pp. 1517–1518. The 135 GPa anchor is
    // their extrapolation. Continue that last slope only through 140 GPa.
    if (pressureGigapascals <= 36.) {
        return std::lerp(mantleSolidusKelvin(22.5), 2800., (pressureGigapascals - 22.5) / (36. - 22.5));
    }
    if (pressureGigapascals <= 61.) {
        return std::lerp(2800., 3050., (pressureGigapascals - 36.) / (61. - 36.));
    }
    return std::lerp(3050., 4180., (pressureGigapascals - 61.) / (135. - 61.));
}

double liquidusKelvin(double pressureGigapascals) {
    // Nikolaou et al. (2019), A4. Use the measured 36 and 61 GPa
    // intervals of Fiquet et al. instead of switching to the A5 fit.
    constexpr auto shallow = [](double pressure) {
        return 2014.497 + pressure * (37.743 - 0.472 * pressure);
    };
    if (pressureGigapascals <= 22.5) {
        return shallow(pressureGigapascals);
    }
    if (pressureGigapascals <= 36.) {
        return std::lerp(shallow(22.5), 3850., (pressureGigapascals - 22.5) / (36. - 22.5));
    }
    // Approximate the deeper liquidus by the last secant, 14 K/GPa.
    return std::lerp(3850., 4200., (pressureGigapascals - 36.) / (61. - 36.));
}

} // namespace

std::optional<SilicateThermalState> silicateThermalState(double specificEnergyJoulesPerKilogram,
                                                         double pressurePascals) noexcept {
    if (!std::isfinite(specificEnergyJoulesPerKilogram) || specificEnergyJoulesPerKilogram < 0. ||
        !(pressurePascals >= 0. && pressurePascals <= 140.e9)) {
        return {};
    }
    const double pressureGigapascals = pressurePascals / 1.e9;
    const double solidus = solidusKelvin(pressureGigapascals);
    const double liquidus = liquidusKelvin(pressureGigapascals);
    constexpr double capacity = silicateHeatCapacityJoulesPerKilogramKelvin;
    constexpr double fusion = silicateFusionEnergyJoulesPerKilogram;
    const double onset = capacity * solidus;
    const double completion = capacity * liquidus + fusion;

    // Invert u = capacity * temperature + fusion * melt mass fraction.
    // The linear phase interval follows Nikolaou et al. (2019), equation 1.
    if (specificEnergyJoulesPerKilogram <= onset) {
        return SilicateThermalState{specificEnergyJoulesPerKilogram / capacity, 0., solidus, liquidus};
    }
    if (specificEnergyJoulesPerKilogram >= completion) {
        return SilicateThermalState{(specificEnergyJoulesPerKilogram - fusion) / capacity, 1., solidus, liquidus};
    }
    const double fraction = (specificEnergyJoulesPerKilogram - onset) / (completion - onset);
    return SilicateThermalState{std::lerp(solidus, liquidus, fraction), fraction, solidus, liquidus};
}

} // namespace derivean::simulation::planet
