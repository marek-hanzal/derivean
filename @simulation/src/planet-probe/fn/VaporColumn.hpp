#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"
#include "surface-contact/fn/SilicateVapor.hpp"

#include <numeric>

namespace derivean::simulation::planet {

[[nodiscard]] inline double silicateVaporKilograms(const atmosphere::AtmosphereColumn& column) noexcept {
    return std::accumulate(column.vaporElements.begin(), column.vaporElements.end(), 0.);
}

[[nodiscard]] inline bool extrapolatedVaporPressure(double contactTemperatureKelvin) noexcept {
    return contactTemperatureKelvin > atmosphere::maximumFittedVaporTemperatureKelvin;
}

// Each atmospheric inventory spans the footprint of its own cubed-sphere cell.
[[nodiscard]] inline double silicateVaporKilogramsPerSquareMeter(const atmosphere::AtmosphereColumn& column,
                                                                 double areaSquareMeters) noexcept {
    return silicateVaporKilograms(column) / areaSquareMeters;
}

} // namespace derivean::simulation::planet
