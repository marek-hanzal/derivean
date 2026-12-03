#pragma once

#include "sphere/type/SphereRiverExchange.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;

// Retreat and subaqueous deposition on the committed marine shoreline.
// If provided, exchanges accumulate source-equivalent cuts and deposits per cell.
void erodeSphereCoasts(SpherePlanet& planet, double dtYears, core::Workers* workers = nullptr,
                       std::span<SphereRiverExchange> exchange = {});

} // namespace derivean::sim
