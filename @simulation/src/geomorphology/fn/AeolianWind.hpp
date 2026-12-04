#pragma once

#include "tectonics/type/SurfaceExchange.hpp"

#include <span>

namespace derivean::planet { struct Planet; }
namespace derivean::core { class Workers; }

namespace derivean::geomorphology {

struct AeolianWindStep {
    bool moved{};
};

// Transport loose dry sediment downwind via Shao & Lu (2000) initiation and
// Martin & Kok (2017, 2018) excess-stress saltation (credits/aeolian.md).
// When annualClimate is true, uses planet.climate.temperature and planet.climate.precipitation;
// dry intervals without annual climate update the hydrostatic datum and use
// planet.climate.surfaceKelvin with zero rain.
// If provided, exchanges accumulate cover deflation and deposition per cell.
AeolianWindStep transportSand(planet::Planet& planet, double years, bool annualClimate,
                              core::Workers* workers = nullptr,
                              std::span<tectonics::SurfaceExchange> exchange = {});

} // namespace derivean::geomorphology
