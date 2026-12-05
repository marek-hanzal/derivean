#pragma once

#include "weather/type/SpectralAir.hpp"
#include "weather/type/WeatherContext.hpp"

namespace derivean::core { class Workers; }

namespace derivean::weather {

void updateAtmosphericDatum(ClimateContext& ctx, core::Workers* workers = nullptr);
// Geological runoff forcing from the long-term wind, terrain and marine fetch.
void updateMeanRain(ClimateContext& ctx, core::Workers* workers = nullptr);
void finalizeClimate(ClimateContext& ctx, const SpectralAir* air = nullptr,
                     core::Workers* workers = nullptr, double dtSec = 0.0);
// Unconditionally stable Backward-Euler area-conservative synoptic diffusion on IcoGrid.
void diffuseMoistureImplicit(const grid::IcoGrid& grid, std::span<float> field,
                             double tauM2, core::Workers* workers = nullptr);

} // namespace derivean::weather
