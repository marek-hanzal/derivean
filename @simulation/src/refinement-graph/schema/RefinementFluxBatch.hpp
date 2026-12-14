#pragma once
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementFluxBatch {
    std::vector<transfer::RefinementFlux> fluxes;
    std::vector<transfer::RefinementEnergyExchange> energyExchanges;
};
} // namespace derivean::simulation::refinement
