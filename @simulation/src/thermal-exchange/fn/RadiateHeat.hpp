#pragma once

#include "material/constant/ThermodynamicConstants.hpp"
#include "silicate-thermal/constant/SilicateEnergy.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "thermal-exchange/fn/ConductHeat.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::planet {

[[nodiscard]] inline double fourthPower(double value) noexcept {
    const double square = value * value;
    return square * square;
}

// Solve c*T + intercept + exposure*T^4 = available specific energy.
// Each phase interval is affine in T. The positive root is unique and the
// smaller of the two single-term bounds starts Newton on the convex side.
[[nodiscard]] inline bool radiateHeat(world::QuantityCount massCounts, double areaSeconds,
                                      world::QuantityCount available, world::QuantityCount& emitted) noexcept {
    if (massCounts <= 0 || !(areaSeconds >= 0.) || available <= 0) {
        return false;
    }
    static const auto surface = silicateMeltingInterval(0.);
    if (!surface) {
        return false;
    }
    const double solidus = surface->solidusKelvin;
    const double liquidus = surface->liquidusKelvin;
    constexpr double capacity = silicateHeatCapacityJoulesPerKilogramKelvin;
    constexpr double latent = silicateFusionEnergyJoulesPerKilogram;
    const double massKilograms = world::massKilograms({.mass = massCounts});
    const double exposure =
        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * areaSeconds / massKilograms;
    const double supplied = world::specificEnergyJoulesPerKilogram(available, massCounts);
    if (!std::isfinite(exposure) || !std::isfinite(supplied)) {
        return false;
    }
    double slope = capacity;
    double intercept = 0.;
    if (supplied >= capacity * liquidus + latent + exposure * fourthPower(liquidus)) {
        intercept = latent;
    } else if (supplied > capacity * solidus + exposure * fourthPower(solidus)) {
        const double latentSlope = latent / (liquidus - solidus);
        slope += latentSlope;
        intercept = -latentSlope * solidus;
    }
    const double target = supplied - intercept;
    double temperature = target / slope;
    if (exposure > 0.) {
        temperature = std::min(temperature, std::sqrt(std::sqrt(target / exposure)));
    }
    // A few binary64 roundoffs cover both polynomial evaluations.
    for (unsigned iteration = 0; iteration < 16; ++iteration) {
        const double radiated = exposure * fourthPower(temperature);
        const double sensible = slope * temperature;
        const double residual = sensible + radiated - target;
        if (std::abs(residual) <= 8. * std::numeric_limits<double>::epsilon() * target) {
            // Keep the smaller side of the balance accurate, from fractional
            // seconds to intervals dominated by reradiated solar energy.
            const double retained = sensible + intercept;
            if (radiated <= retained) {
                return world::quantizeHeat(radiated * massKilograms, emitted) && emitted < available;
            }
            world::QuantityCount stock{};
            if (!world::quantizeHeat(retained * massKilograms, stock) || stock <= 0 || stock > available) {
                return false;
            }
            emitted = available - stock;
            return true;
        }
        temperature -= temperature * residual / (sensible + 4. * radiated);
    }
    return false;
}

} // namespace derivean::simulation::planet
