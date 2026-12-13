#pragma once

#include "free-surface/schema/SurfaceExchange.hpp"
#include "plate-balance/schema/PlateBalanceWorkspace.hpp"
#include "plate-balance/schema/PlateResistance.hpp"
#include "plate-transport/schema/PlateSection.hpp"
#include "surface-strain/schema/SurfaceStrain.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::planet {

struct PlateWorkspace {
    PlateBalanceWorkspace balance;
    std::vector<SurfaceExchange> exchange;
    std::vector<SurfaceExchange> basalExchange;
    std::vector<PlateSection> sections;
    std::vector<PlateResistance> resistance;
    std::vector<SurfaceStrain> motion;
    std::vector<std::uint32_t> markerCells;
    std::vector<double> mobility;
    std::vector<double> drag;
    std::vector<double> requestedKilogramsPerSecond;
    std::vector<double> correctionKilogramsPerSecond;
    std::vector<double> coupledRates;
};

} // namespace derivean::simulation::planet
