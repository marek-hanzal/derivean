#pragma once

#include "magmatism/type/ProvinceEruption.hpp"

#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::magmatism {

// Move mantle melt into hot crust and publish the energy exchanged by both
// the mantle and the surface over the interval. If `outEruptions` is provided,
// province-scale volcanic pulses are appended there for the composition root to record.
void stepHeatPipes(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr,
                   std::vector<ProvinceEruptionPulse>* outEruptions = nullptr);

// Total dissolved CO₂ currently stored across all crustal magmatic stocks (mol).
double magmaticCrustCarbonMol(const planet::Planet& planet);

} // namespace derivean::magmatism
