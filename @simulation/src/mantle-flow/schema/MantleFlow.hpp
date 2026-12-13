#pragma once

#include "mantle-flow/schema/MantleMotion.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "thermal-history/schema/ThermalBudget.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-balance/schema/MaterialBalance.hpp"

#include <memory>
#include <vector>

namespace derivean::simulation::planet {

// One physical interval. All fields are ordered by silicate layer from the
// core outwards, then surface index. Rates are evaluated at the left endpoint.
struct MantleFlow {
    time::SimulationClock start{};
    double durationSeconds{};
    std::shared_ptr<const std::vector<MantleResponse>> responses;
    std::shared_ptr<const std::vector<MantleMotion>> motions;
    // Actual heat transferred by unresolved mixing through each upper
    // face. Positive towards the surface. The outer boundary has no mixing.
    std::vector<world::QuantityCount> outwardHeatCounts;
    // At a closed boundary the thermal continuation is empty. Preserve
    // just the input needed to reconstruct this interval on cold load.
    std::vector<world::QuantityCount> closedIntervalInputCounts;
    ThermalBudget closedIntervalInputBudget{};
    std::shared_ptr<const std::vector<double>> conductanceWattsPerKelvin;
};

} // namespace derivean::simulation::planet
