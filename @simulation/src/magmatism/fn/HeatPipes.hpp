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
// province-scale volcanic events are appended there instead of mutating planet.events.
void stepHeatPipes(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr,
                   std::vector<ProvinceEruption>* outEruptions = nullptr);

// Record typed province eruptions into planet.events via spatial/temporal continuity merging.
void recordProvinceEruptions(planet::Planet& planet, std::span<const ProvinceEruption> eruptions);

// Total dissolved CO₂ currently stored across all crustal magmatic stocks (mol).
double magmaticCrustCarbonMol(const planet::Planet& planet);

} // namespace derivean::magmatism
