#pragma once

#include "planet/constant/PlanetConstants.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <array>
#include <limits>
#include <span>

namespace derivean::simulation::planet {

// Fixed by the number of dry silicate shells, excluding metal and vacuum.
inline constexpr auto mantleLayers = referenceRadiiMeters.size() - 2;
using ColumnValues = std::array<double, mantleLayers>;
using ColumnHeat = std::array<world::QuantityCount, mantleLayers - 1>;

// Backward Euler with a conductance frozen at the start of the interval.
// Eliminate the bottom layer first. A heat capacity C behind an integrated
// conductance K presents C*K/(C+K) to the next layer. This stays bounded
// even for nearly instantaneous equilibration. Recover the heat at each
// interface directly, without subtracting nearly equal final temperatures.
[[nodiscard]] inline bool mixColumn(const ColumnValues& massKilograms,
                                    const ColumnValues& specificEnergyJoulesPerKilogram,
                                    std::span<const SilicateMeltingInterval, mantleLayers> intervals,
                                    const std::array<double, mantleLayers - 1>& conductanceJoulesPerKelvin,
                                    ColumnHeat& heatCounts) noexcept {
    constexpr double capacity = silicateHeatCapacityJoulesPerKilogramKelvin;
    constexpr double latent = silicateFusionEnergyJoulesPerKilogram;
    enum class Phase { Solid, Melting, Liquid };
    std::array<Phase, mantleLayers> phases{};
    for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
        const auto [solidus, liquidus] = intervals[layer];
        const double specific = specificEnergyJoulesPerKilogram[layer];
        phases[layer] = specific <= capacity * solidus             ? Phase::Solid
                        : specific >= capacity * liquidus + latent ? Phase::Liquid
                                                                   : Phase::Melting;
    }

    // Piecewise linear energy law. Try the predicted phases first. A large
    // step can cross both boundaries, so even a cycle has a finite fallback.
    constexpr unsigned combinations = 81;
    static_assert(mantleLayers == 4);
    for (unsigned attempt = 0; attempt < 4 + combinations; ++attempt) {
        if (attempt >= 4) {
            unsigned code = attempt - 4;
            for (auto& phase : phases) {
                phase = static_cast<Phase>(code % 3);
                code /= 3;
            }
        }
        ColumnValues temperature{};
        ColumnValues effectiveCapacity{};
        ColumnValues coupling{};
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            const auto [solidus, liquidus] = intervals[layer];
            const double extra = phases[layer] == Phase::Melting ? latent / (liquidus - solidus) : 0.;
            const double intercept = phases[layer] == Phase::Liquid ? latent : -extra * solidus;
            const double specific = specificEnergyJoulesPerKilogram[layer];
            const double freeTemperature = (specific - intercept) / (capacity + extra);
            const double lower = layer ? coupling[layer - 1] : 0.;
            const double combined = massKilograms[layer] * (capacity + extra) + lower;
            effectiveCapacity[layer] = combined;
            temperature[layer] = freeTemperature;
            if (layer) {
                temperature[layer] += lower / combined * (temperature[layer - 1] - freeTemperature);
            }
            if (layer + 1 < mantleLayers) {
                const double conductance = conductanceJoulesPerKelvin[layer];
                coupling[layer] = combined * (conductance / (conductance + combined));
            }
        }

        ColumnValues transferred{};
        for (auto layer = mantleLayers - 1; layer-- > 0;) {
            transferred[layer] = coupling[layer] * (temperature[layer] - temperature[layer + 1]);
            temperature[layer] -= transferred[layer] / effectiveCapacity[layer];
        }
        bool consistent = true;
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            const auto [solidus, liquidus] = intervals[layer];
            const double value = temperature[layer];
            // Adjacent laws coincide at a boundary. Permit roundoff in the
            // four eliminations and four back substitutions there.
            const double tolerance = 32. * std::numeric_limits<double>::epsilon() * liquidus;
            if ((phases[layer] == Phase::Solid && value > solidus + tolerance) ||
                (phases[layer] == Phase::Liquid && value < liquidus - tolerance) ||
                (phases[layer] == Phase::Melting && (value < solidus - tolerance || value > liquidus + tolerance))) {
                phases[layer] = value <= solidus ? Phase::Solid : value >= liquidus ? Phase::Liquid : Phase::Melting;
                consistent = false;
            }
        }
        if (consistent) {
            for (std::size_t layer = 0; layer < heatCounts.size(); ++layer) {
                if (!world::quantizeHeat(transferred[layer], heatCounts[layer])) {
                    return false;
                }
            }
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::planet
