#pragma once

#include "rheology/fn/Rheology.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

void depositSlabCoolingToMantle(const MantleFeedbackInput& input, std::vector<double>& slabCooling);

void updateFaultPlasticSlip(const TectonicsContext& ctx, double dtYears,
                            const rheology::LidFlow& flow, std::span<const double> edgeClosing,
                            core::Workers* workers);

} // namespace derivean::tectonics
