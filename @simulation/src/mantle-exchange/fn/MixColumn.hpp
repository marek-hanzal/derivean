#pragma once

#include "planet/constant/PlanetConstants.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <array>
#include <cmath>

namespace derivean::simulation::planet {

// Fixed by the number of dry silicate shells, excluding metal and vacuum.
inline constexpr auto mantleLayers = referenceRadiiMeters.size() - 2;
using ColumnValues = std::array<double, mantleLayers>;
using ColumnHeat = std::array<world::QuantityCount, mantleLayers - 1>;

// Bower et al. (2018), equations 3 and 9. In the fixed-volume model
// c dT + L d(melt fraction) is the transported specific energy gradient.
// For conductance K integrated over the interval, transfer (K/c) times
// the final difference of specific energies. Mixing equal temperatures
// alone leaves a spurious latent contrast for the next resolved overturn.
[[nodiscard]] inline bool mixColumn(const ColumnValues& massKilograms,
                                    const ColumnValues& specificEnergyJoulesPerKilogram,
                                    const std::array<double, mantleLayers - 1>& conductanceJoulesPerKelvin,
                                    ColumnHeat& heatCounts) noexcept {
    auto specific = specificEnergyJoulesPerKilogram;
    ColumnValues effectiveMass{};
    std::array<double, mantleLayers - 1> couplingMass{};
    // Eliminate the deep end of the implicit chain first. Its resistance
    // limits the coupling even when many turnovers fit in the interval.
    for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
        const auto lower = layer ? couplingMass[layer - 1] : 0.;
        const auto combined = massKilograms[layer] + lower;
        if (!(massKilograms[layer] > 0.) || !std::isfinite(combined) || !(specific[layer] >= 0.) ||
            !std::isfinite(specific[layer])) {
            return false;
        }
        effectiveMass[layer] = combined;
        if (layer) {
            specific[layer] += (lower / combined) * (specific[layer - 1] - specific[layer]);
        }
        if (layer < couplingMass.size()) {
            const auto exchanged = conductanceJoulesPerKelvin[layer] / silicateHeatCapacityJoulesPerKilogramKelvin;
            if (!(exchanged >= 0.) || !std::isfinite(combined + exchanged)) {
                return false;
            }
            couplingMass[layer] = combined * (exchanged / (combined + exchanged));
        }
    }
    // Back substitute the flux itself. Small exchanges survive even when
    // they are below the floating point spacing of a reservoir's energy.
    for (auto layer = mantleLayers - 1; layer-- > 0;) {
        const auto heat = couplingMass[layer] * (specific[layer] - specific[layer + 1]);
        if (!world::quantizeHeat(heat, heatCounts[layer])) {
            return false;
        }
        specific[layer] -= heat / effectiveMass[layer];
    }
    return true;
}

} // namespace derivean::simulation::planet
