#pragma once

#include "magma/constant/InitialSilicate.hpp"
#include "magma/schema/LocalSilicatePhase.hpp"
#include "magma/schema/MeltingInterval.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

// Dry peridotite. Pressure in GPa, temperatures in K. The independent
// regressions in Nikolaou et al. (2019), A1–A5 disagree at their joins.
// Interpolate through Fiquet et al. (2010), pp. 1517–1518. See credits.
[[nodiscard]] inline std::optional<MeltingInterval> meltingInterval(double pressurePascals) noexcept {
    if (!(pressurePascals >= 0.0 && pressurePascals <= 140.e9)) {
        return {};
    }
    const double pressure = pressurePascals / 1.e9;
    const auto shallowSolidus = [](double value) {
        return referenceSolidusKelvin + value * (132.899 - 5.904 * value);
    };
    const auto middleSolidus = [](double value) {
        return 1359.15 - 5.7 * value + 390.0 * std::log(value);
    };
    const auto shallowLiquidus = [](double value) {
        return referenceLiquidusKelvin + value * (37.743 - 0.472 * value);
    };
    const auto deepSolidus = [](double value) {
        return 1762.722 + value * (31.595 - 0.102 * value);
    };
    const auto deepLiquidus = [](double value) {
        return 1803.547 + value * (50.810 - 0.185 * value);
    };
    if (pressure <= 22.5) {
        // Herzberg et al. (2000) report new solidus measurements starting at 5 GPa.
        const double solidus = pressure <= 2.7 ? shallowSolidus(pressure)
                               : pressure < 5.
                                   ? std::lerp(shallowSolidus(2.7), middleSolidus(5.), (pressure - 2.7) / (5. - 2.7))
                                   : middleSolidus(pressure);
        return MeltingInterval{solidus, shallowLiquidus(pressure)};
    }
    constexpr MeltingInterval at36{2800., 3850.};
    constexpr MeltingInterval at61{3050., 4200.};
    if (pressure <= 36.) {
        const double position = (pressure - 22.5) / (36. - 22.5);
        return MeltingInterval{std::lerp(middleSolidus(22.5), at36.solidusKelvin, position),
                               std::lerp(shallowLiquidus(22.5), at36.liquidusKelvin, position)};
    }
    if (pressure <= 61.) {
        const double position = (pressure - 36.) / (61. - 36.);
        return MeltingInterval{std::lerp(at36.solidusKelvin, at61.solidusKelvin, position),
                               std::lerp(at36.liquidusKelvin, at61.liquidusKelvin, position)};
    }
    // Only the solidus is reported numerically at 112 GPa. Recover the
    // fitted liquidus there and the fitted solidus at the 135 GPa reference.
    constexpr double solidusAt112Kelvin = 3910.;
    if (pressure <= 112.) {
        const double position = (pressure - 61.) / (112. - 61.);
        return MeltingInterval{std::lerp(at61.solidusKelvin, solidusAt112Kelvin, position),
                               deepLiquidus(pressure) +
                                   std::lerp(at61.liquidusKelvin - deepLiquidus(61.), 0., position)};
    }
    const double solidus = pressure < 135.
                               ? std::lerp(solidusAt112Kelvin, deepSolidus(135.), (pressure - 112.) / (135. - 112.))
                               : deepSolidus(pressure);
    return MeltingInterval{solidus, deepLiquidus(pressure)};
}

// First compress at fixed phase, then exchange sensible and latent heat
// at the sample pressure. This diagnostic never changes potential enthalpy.
[[nodiscard]] inline LocalSilicatePhase equilibrateSilicate(MeltingInterval interval,
                                                            double compressedTemperatureKelvin,
                                                            double referenceMeltFraction) noexcept {
    constexpr double latentTemperature = latentHeatJoulesPerKilogram / specificHeatJoulesPerKilogramKelvin;
    const double equivalent = compressedTemperatureKelvin + latentTemperature * referenceMeltFraction;
    const double fraction = std::clamp((equivalent - interval.solidusKelvin) /
                                           (interval.liquidusKelvin - interval.solidusKelvin + latentTemperature),
                                       0.0, 1.0);
    return {equivalent - latentTemperature * fraction, fraction};
}

} // namespace derivean::simulation::magma
