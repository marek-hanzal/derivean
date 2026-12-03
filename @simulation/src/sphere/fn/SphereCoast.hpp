#pragma once

#include "sphere/type/SphereRiverExchange.hpp"

#include <span>

namespace derivean::sim {

class Workers;
struct SpherePlanet;

// Retreat and subaqueous deposition on the committed marine shoreline.
// If provided, exchanges accumulate source-equivalent cuts and deposits per cell.
void erodeSphereCoasts(SpherePlanet& planet, double dtYears, Workers* workers = nullptr,
                       std::span<SphereRiverExchange> exchange = {});

} // namespace derivean::sim
