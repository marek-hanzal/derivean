#pragma once

#include "core/fn/Exact.hpp"

#include <algorithm>

namespace derivean::hydrology {

inline constexpr float StormShare = 0.06f;

// Linear open-water evaporation demand (m/yr) at annual mean temperature (°C).
inline constexpr float evaporationDemand(float celsius) {
    const float demand = 0.25f + 0.035f * celsius;
    return demand < 0.05f ? 0.05f : demand > 1.6f ? 1.6f : demand;
}

// Energy-limited Priestley & Taylor (1972) potential evapotranspiration (m/yr) from
// local annual mean temperature (°C): PET = α_PT * [Δ/(Δ + γ)] * R_n / (ρ_w L_v),
// with α_PT = 1.26, γ = 66 Pa/K, and saturating net surface radiation R_n(T).
inline float evaporativeDemand(float temperature) {
    const double tc = std::clamp(double(temperature), -40.0, 95.0);
    const double denom = tc + 237.3;
    const double esPa = 610.8 * core::exact::exp((17.27 * tc) / denom);
    const double delta = (4098.0 * esPa) / (denom * denom); // d(e_s)/dT in Pa/K
    constexpr double Gamma = 66.0;                          // Pa/K psychrometric constant
    constexpr double AlphaPT = 1.26;                        // Priestley & Taylor (1972)
    constexpr double Wm2ToMPerYr = 31557600.0 / (1000.0 * 2.45e6); // 1 W/m² -> m/yr liquid equivalent
    const double netRadWm2 = std::clamp(58.0 + 1.15 * std::max(tc, -20.0), 15.0, 145.0);
    const double pet = AlphaPT * (delta / (delta + Gamma)) * netRadWm2 * Wm2ToMPerYr;
    return float(std::clamp(pet, 0.05, 2.5));
}

// Annual runoff in m/yr from precipitation and the local annual mean temperature.
// The mean balance (Budyko) says how much is left after evaporation; on top of it a fixed share
// of whatever falls runs off in storms before the air can take it back, which is the water that
// shapes a desert.
inline float runoffOf(float rain, float temperature) {
    if (rain <= 1e-4f) return 0;
    const float demand = evaporativeDemand(temperature);
    return rain * (StormShare + (1.0f - StormShare) * float(core::exact::exp(-double(demand) / double(rain))));
}

// 0..1: the share of evaporative demand that precipitation leaves unmet; 0 where rain keeps up.
inline float aridityOf(float rain, float celsius) {
    return std::clamp(1.0f - std::max(0.0f, rain) / evaporationDemand(celsius), 0.0f, 1.0f);
}

} // namespace derivean::hydrology
