#pragma once

#include "magma/schema/SilicateReading.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "pyrolite/fn/SolidDensity.hpp"
#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

// Dry pyrolite. The phase law supplies mass fractions, so specific volumes add.
[[nodiscard]] inline std::optional<double> silicateDensityKilogramsPerCubicMeter(
    double pressurePascals, const SilicateReading& phase, double previousLiquidDensity = 0.) noexcept {
    if (!(phase.meltFraction >= 0. && phase.meltFraction <= 1.)) {
        return {};
    }
    double specificVolume = 0.;
    if (phase.meltFraction < 1.) {
        const auto solid = pyrolite::solidDensityKilogramsPerCubicMeter(pressurePascals, phase.temperatureKelvin);
        if (!solid) {
            return {};
        }
        specificVolume = (1. - phase.meltFraction) / *solid;
    }
    if (phase.meltFraction > 0.) {
        const auto liquid = pyrolite::meltDensityKilogramsPerCubicMeter(pressurePascals, phase.temperatureKelvin,
                                                                        previousLiquidDensity);
        if (!liquid) {
            return {};
        }
        specificVolume += phase.meltFraction / *liquid;
    }
    return 1. / specificVolume;
}
} // namespace derivean::simulation::magma
