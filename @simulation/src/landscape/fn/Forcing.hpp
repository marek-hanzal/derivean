#pragma once

#include "core/fn/Exact.hpp"
#include "landscape/type/Level.hpp"
#include "landscape/type/Setting.hpp"
#include "strata/type/Column.hpp"

namespace derivean::sim {

// Where a world position reads the planet grid. The planet moves crust in whole cells along its
// axes; this smooth seeded offset keeps coasts and belts from inheriting that grid.
Vec2 planetPoint(uint64_t seed, Vec2 position);

// The inverse: the world position that reads the planet grid at `planetPosition`.
Vec2 worldPoint(uint64_t seed, Vec2 planetPosition);

// What the planet imposes on one point of a landscape for the length of a replay.
struct Forcing {
    float tectonic{};     // m/yr the surface rises as crust stacks or stretches, distributed by structure
    float residual{};     // m/yr of direct surface motion, including fault-block tilting
    float weakness{};     // 0..1, regional fault zones
    float rain{};         // m/yr, annual precipitation before local relief redistributes it
    float warmth{};       // °C, annual mean reduced to sea level
    float windX{}, windZ{};   // m/s, direction of travel
    StrataColumn strata;
};

Forcing forcingAt(const Setting& setting, Vec2 position);

// 0..1: crushed rock along fractures spaced about `spacing` metres apart, aligned with the fabric.
float fractureAt(uint64_t seed, Vec2 material, double strike, double spacing);

// Seeded roughness of an initial surface at about `wavelength` metres, in [-1, 1].
float roughnessAt(uint64_t seed, Vec2 material, double wavelength);
// Height of the seeded roughness a level starts with and the wavelength it sits at. It only breaks
// the symmetry of an interpolated surface; relief comes from what the replay does with it.
inline constexpr float RoughHeight[LevelCount] = {0, 14.0f, 2.2f, 0.22f, 0.02f};
inline constexpr double RoughLength[LevelCount] = {0, 9000.0, 620.0, 42.0, 2.6};

// Seeded rock quality: a factor around one on erodibility, varying over about `wavelength` metres.
// Without it a uniform slope has nothing to choose its valleys by and cuts them at even spacing.
float qualityAt(uint64_t seed, Vec2 material, double wavelength);
// Cells over which the seeded rock quality varies. Its finest part must stay wider than the valleys
// a level draws, or every cell erodes at a pace of its own and the relief is that of the pattern.
inline constexpr double QualitySpan[LevelCount] = {0, 48.0, 48.0, 48.0, 14.0};

double seaLevelAt(const Setting& setting, double time);

inline constexpr float StormShare = 0.06f;

// Energy-limited Priestley & Taylor (1972) potential evapotranspiration (m/yr) from
// local annual mean temperature (°C): PET = α_PT * [Δ/(Δ + γ)] * R_n / (ρ_w L_v),
// with α_PT = 1.26, γ = 66 Pa/K, and saturating net surface radiation R_n(T).
inline float evaporativeDemand(float temperature) {
    const double tc = std::clamp(double(temperature), -40.0, 95.0);
    const double denom = tc + 237.3;
    const double esPa = 610.8 * exact::exp((17.27 * tc) / denom);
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
    return rain * (StormShare + (1.0f - StormShare) * float(exact::exp(-double(demand) / double(rain))));
}

} // namespace derivean::sim
