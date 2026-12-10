#pragma once

#include <algorithm>
#include <limits>

namespace derivean::simulation::thermalConvection {

// The reference adiabat scales with the parcel's initial temperature.
[[nodiscard]] constexpr double superadiabaticTemperatureDifferenceKelvin(double outerTemperatureKelvin,
                                                                         double innerTemperatureKelvin,
                                                                         double adiabaticRiseRatio) noexcept {
    return (innerTemperatureKelvin - outerTemperatureKelvin) - adiabaticRiseRatio * outerTemperatureKelvin;
}

[[nodiscard]] constexpr double positiveSuperadiabaticDifferenceKelvin(double outerTemperatureKelvin,
                                                                      double innerTemperatureKelvin,
                                                                      double adiabaticRiseRatio) noexcept {
    const double excess =
        superadiabaticTemperatureDifferenceKelvin(outerTemperatureKelvin, innerTemperatureKelvin, adiabaticRiseRatio);
    const double roundingError =
        32.0 * std::numeric_limits<double>::epsilon() * std::max(outerTemperatureKelvin, innerTemperatureKelvin);
    return excess > roundingError ? excess : 0.0;
}

} // namespace derivean::simulation::thermalConvection
