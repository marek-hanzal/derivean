#pragma once

#include "magma/schema/SilicateReading.hpp"
#include "magma/schema/SilicateVolume.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "pyrolite/fn/SolidDensity.hpp"
#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

// Dry pyrolite. The phase law supplies mass fractions, so specific volumes add.
[[nodiscard]] inline std::optional<SilicateVolume> silicateVolume(double pressurePascals, const SilicateReading& phase,
                                                                  double previousLiquidDensity = 0.) noexcept {
    if (!(phase.meltFraction >= 0. && phase.meltFraction <= 1.)) {
        return {};
    }
    double solidVolume = 0.;
    double meltVolume = 0.;
    if (phase.meltFraction < 1.) {
        const auto solid = pyrolite::solidDensityKilogramsPerCubicMeter(pressurePascals, phase.temperatureKelvin);
        if (!solid) {
            return {};
        }
        solidVolume = (1. - phase.meltFraction) / *solid;
    }
    if (phase.meltFraction > 0.) {
        const auto liquid = pyrolite::meltDensityKilogramsPerCubicMeter(pressurePascals, phase.temperatureKelvin,
                                                                        previousLiquidDensity);
        if (!liquid) {
            return {};
        }
        meltVolume = phase.meltFraction / *liquid;
    }
    const double specificVolume = solidVolume + meltVolume;
    return SilicateVolume{1. / specificVolume, meltVolume / specificVolume};
}
} // namespace derivean::simulation::magma
