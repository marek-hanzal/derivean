#pragma once

#include "planet/type/Planet.hpp"
#include "weather/type/SpectralAir.hpp"

namespace derivean::core { class Workers; }

namespace derivean::weather {

void updateAtmosphericDatum(planet::Planet& planet, core::Workers* workers = nullptr);
// Geological runoff forcing from the long-term wind, terrain and marine fetch.
void updateMeanRain(planet::Planet& planet, core::Workers* workers = nullptr);
void finalizeClimate(planet::Planet& planet, const SpectralAir* air = nullptr, core::Workers* workers = nullptr);

} // namespace derivean::weather
