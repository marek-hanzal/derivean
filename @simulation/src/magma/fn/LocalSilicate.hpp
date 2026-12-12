#pragma once

#include "magma/constant/InitialSilicate.hpp"
#include "magma/schema/LocalSilicatePhase.hpp"
#include "magma/schema/MeltingInterval.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

// Nikolaou et al. (2019), A1–A5. Herzberg et al. (2000) specify the natural logarithm.
// Use the lower mantle liquidus above 22.5 GPa, as for the solidus (see credits).
[[nodiscard]] inline std::optional<MeltingInterval> meltingInterval(double pressurePascals) noexcept {
    if (!(pressurePascals >= 0.0 && pressurePascals <= 140.0e9)) {
        return {};
    }
    const double pressure = pressurePascals / 1.0e9;
    if (pressure > 22.5) {
        return MeltingInterval{1762.722 + pressure * (31.595 - 0.102 * pressure),
                               1803.547 + pressure * (50.810 - 0.185 * pressure)};
    }
    const double solidus = pressure <= 2.7 ? referenceSolidusKelvin + pressure * (132.899 - 5.904 * pressure)
                                           : 1359.15 - 5.7 * pressure + 390.0 * std::log(pressure);
    return MeltingInterval{solidus, referenceLiquidusKelvin + pressure * (37.743 - 0.472 * pressure)};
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
