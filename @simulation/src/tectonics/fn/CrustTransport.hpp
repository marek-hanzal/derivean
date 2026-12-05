#pragma once

#include "tectonics/type/TectonicsContext.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

void moveCrust(const CrustTransportContext& ctx, std::span<const double> flux, double dtYears,
               core::Workers* workers, bool writeDivergence = true, bool advectFaultsFlag = true);

} // namespace derivean::tectonics
