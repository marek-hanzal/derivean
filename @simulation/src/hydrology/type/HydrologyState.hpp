#pragma once

#include "tectonics/type/SurfaceExchange.hpp"

#include <vector>

namespace derivean::hydrology {

// Remaining annual runoff funding after the standing-water solve.
struct RiverFunding {
    std::vector<double> marineAllowanceM3;
    double availableM3{};
};

// Continental standing freshwater, Priority-Flood fluvial discharge, and landform erosion exchange.
struct HydrologyState {
    double freshwaterVolume{};                // m³ of surface water inventory reserved in standing freshwater
    std::vector<double> freshwaterCellM3;     // m³ of standing freshwater carried between geological steps
    std::vector<double> freshwaterLevel;      // m above PlanetRadius, derived standing freshwater head
    std::vector<float> riverDischarge;        // m³/yr persisted Priority-Flood river discharge (DREV-014)
    std::vector<float> riverLevel;            // m above PlanetRadius, channel stage only
    std::vector<tectonics::SurfaceExchange> landformExchange; // accepted fluvial exchange since the last refinement step
};

} // namespace derivean::hydrology
