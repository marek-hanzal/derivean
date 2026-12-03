#pragma once

#include "core/fn/Exact.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::weather {

inline constexpr double StandardPressurePa = 101325.0;
inline constexpr double WeatherScaleHeight = 8400.0; // m, reference Earth scale height (U.S. Standard Atmosphere 1976)
inline constexpr double WeatherLapseRate = 0.0065;   // K/m, reference tropospheric lapse rate
// Fixed quarter-hour weather advection/convection substep interval.
inline constexpr double WeatherStepSeconds = 15.0 * 60.0;

inline double weatherDatum(const planet::Planet& planet) { return planet.climate.weatherDatumM; }

// Hydrostatic scale height H = R T / (M g) (m) for arbitrary planetary temperature & mean molar mass.
inline double atmosphericScaleHeightM(double kelvin, double molarMassKg = 0.028964) {
    constexpr double GasConstant = 8.31446261815324;
    constexpr double SurfaceGravity = 9.81;
    return std::clamp((GasConstant * std::max(100.0, kelvin)) / (std::max(0.002, molarMassKg) * SurfaceGravity),
                      1500.0, 80'000.0);
}

// Effective column water vapour capacity (kg/m²) from IAPWS / Murphy-Koop saturation pressure
// with vapour scale height H_v ≈ 2.25 km (~25 kg/m² at 288 K, ~4.8 kg/m² at 273 K), without
// any artificial 45 °C ceiling so hot greenhouse & volcanic steam plumes carry true moisture.
inline double vapourCapacity(double kelvin) {
    constexpr double Rv = 461.52;
    constexpr double VapourScaleHeightM = 2250.0;
    const double t = std::max(180.0, kelvin);
    const double esPa = radiation::saturatedWaterPressurePa(t);
    const double rhoSat = esPa / (Rv * t);
    return std::max(1.0e-4, rhoSat * VapourScaleHeightM);
}

} // namespace derivean::weather
