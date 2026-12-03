#pragma once

#include "hydrology/type/RiverExchange.hpp"

#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::sim {
// Retreat and subaqueous deposition on the committed marine shoreline.
// If provided, exchanges accumulate source-equivalent cuts and deposits per cell.
void erodeSphereCoasts(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr,
                       std::span<hydrology::RiverExchange> exchange = {});

} // namespace derivean::sim
