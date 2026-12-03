#pragma once

#include "planet/type/Planet.hpp"

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpectralAir;

// Temporary W4-D stub until weather/ extracts SphereClimate.cpp.
void updateSphereAtmosphericDatum(planet::Planet& planet, core::Workers* workers = nullptr);
void updateMeanSphereRain(planet::Planet& planet, core::Workers* workers = nullptr);
void finalizeSphereClimate(planet::Planet& planet, const SpectralAir* air = nullptr, core::Workers* workers = nullptr);

} // namespace derivean::sim
