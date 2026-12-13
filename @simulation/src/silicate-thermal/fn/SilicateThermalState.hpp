#pragma once

#include "silicate-thermal/schema/SilicateThermalState.hpp"

#include "silicate-thermal/constant/SilicateEnergy.hpp"
#include "silicate-thermal/schema/SilicateMeltingInterval.hpp"
#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<SilicateMeltingInterval> silicateMeltingInterval(double pressurePascals) noexcept;

// For a fixed pressure the same melting interval applies to every stock of this constituent.
[[nodiscard]] inline std::optional<SilicateThermalState> silicateThermalState(
    double specificEnergyJoulesPerKilogram, const SilicateMeltingInterval& interval) noexcept {
    if (!std::isfinite(specificEnergyJoulesPerKilogram) || specificEnergyJoulesPerKilogram < 0.) {
        return {};
    }
    const auto [solidus, liquidus] = interval;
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

// The energy reference is the solid at 0 K. Only the dry silicate end member is covered.
[[nodiscard]] std::optional<SilicateThermalState> silicateThermalState(double specificEnergyJoulesPerKilogram,
                                                                       double pressurePascals) noexcept;

} // namespace derivean::simulation::planet
