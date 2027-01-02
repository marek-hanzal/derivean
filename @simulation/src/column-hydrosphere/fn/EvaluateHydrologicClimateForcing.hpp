#pragma once

#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/schema/HydrologicClimateForcingResult.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Evaluates physical hydrologic forcing over a step:
// 1. Flashes water off molten, supercritical (>= 647.096 K), or strictly superheated (T_i > T_boil(P) + margin)
//    columns. Vaporizes 100% into steam only when every column is molten or supercritical (even from vacuum), while
//    subcritical global superheat closes via exact Dalton Clausius-Clapeyron saturation equilibrium without
//    supersaturation. Outputs subBoilingMaskOut so Fill-Spill-Merge never routes runoff back into molten/boiling pits.
// 2. When applyClimateWeatherCycle is true and an atmosphere is present, computes Clausius-Clapeyron evaporation
//    strictly from wet sub-boiling columns (Held & Soden 2006; Trenberth et al. 2007), diffuses moisture over
//    L_moist = 2,500 km (Trenberth 1998), applies Hadley/Ferrel/Polar belts and zonal orographic uplift/rain shadow
//    (Roe 2005), and closes dimensionless Budyko (1974) aridity so arid basins stay dry while conserving 100% of H2O.
// 3. Drains atmosphere.condensedSurfaceWaterMassKilograms into routedColumnWaterMassOut whenever cool columns exist,
//    reusing normalized step precipitation weights when applyClimateWeatherCycle is false and stepClimateCache is
//    valid.
[[nodiscard]] HydrologicClimateForcingResult evaluateHydrologicClimateForcing(
    planetColumns::PlanetColumns& columns, std::span<const double> unloadedBedrockElevationMeters,
    double elapsedSeconds, double durationSeconds, bool applyClimateWeatherCycle,
    std::vector<double>& routedColumnWaterMassOut, std::vector<std::uint8_t>& subBoilingMaskOut,
    core::WorkQueue* workQueue = nullptr, HydrosphereErosionClimateContext* erosionClimateOut = nullptr,
    columnClimate::TwoDimensionalSurfaceWindField* surfaceWindFieldOut = nullptr,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr,
    std::span<double> routingBedrockElevationsInOut = {}, bool applyCoupledWaterLoadIsostasy = true,
    const columnClimate::TwoDimensionalSurfaceWindField** activeSurfaceWindFieldOut = nullptr);

} // namespace derivean::simulation::columnHydrosphere
