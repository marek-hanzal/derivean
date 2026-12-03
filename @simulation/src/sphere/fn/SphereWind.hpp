#pragma once

#include "hydrology/type/RiverExchange.hpp"

#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::sim {
struct SphereWindStep {
    bool moved{};
};

// Transport loose dry sediment downwind via Shao & Lu (2000) initiation and
// Martin & Kok (2017, 2018) excess-stress saltation (credits/aeolian.md).
// When annualClimate is true, uses planet.temperature and planet.precipitation;
// dry intervals without annual climate update the hydrostatic datum and use
// planet.surfaceKelvin with zero rain.
// If provided, exchanges accumulate cover deflation and deposition per cell.
SphereWindStep transportSphereSand(planet::Planet& planet, double years, bool annualClimate,
                                   core::Workers* workers = nullptr,
                                   std::span<hydrology::RiverExchange> exchange = {});

} // namespace derivean::sim
