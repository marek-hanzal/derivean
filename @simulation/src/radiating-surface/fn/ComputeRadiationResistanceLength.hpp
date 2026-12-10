#pragma once

namespace derivean::simulation::radiatingSurface {

// Match the conductive resistance over this length to the linearized radiation resistance.
[[nodiscard]] constexpr double computeRadiationResistanceLengthMeters(double conductivityWattsPerMeterKelvin,
                                                                      double surfaceTemperatureKelvin,
                                                                      double surfaceFluxWattsPerSquareMeter) noexcept {
    return conductivityWattsPerMeterKelvin * surfaceTemperatureKelvin / (4.0 * surfaceFluxWattsPerSquareMeter);
}

} // namespace derivean::simulation::radiatingSurface
