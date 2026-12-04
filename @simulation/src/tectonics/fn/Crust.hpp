#pragma once

#include "tectonics/type/TectonicsContext.hpp"

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

void remeltOpenCrust(const RemeltCrustContext& ctx);
void exchangeCrust(const CrustExchangeInput& input, double dtYears, core::Workers* workers = nullptr);
void updateCrustGeotherm(const CrustGeothermInput& input, core::Workers* workers = nullptr);

} // namespace derivean::tectonics
