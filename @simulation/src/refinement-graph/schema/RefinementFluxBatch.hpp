#pragma once
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "spatial-dependency/schema/SpatialRead.hpp"
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementFluxBatch {
    std::vector<transfer::RefinementFlux> fluxes;
    std::vector<transfer::RefinementEnergyExchange> energyExchanges;
    std::vector<SpatialRead> reads{};
};
} // namespace derivean::simulation::refinement
