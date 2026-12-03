#pragma once

#include "rheology/fn/Rheology.hpp"

#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

void depositSlabCoolingToMantle(const planet::Planet& planet, std::vector<double>& slabCooling);

void updateFaultPlasticSlip(planet::Planet& planet, double dtYears,
                            const rheology::LidFlow& flow, std::span<const double> edgeClosing,
                            core::Workers* workers);

} // namespace derivean::tectonics
