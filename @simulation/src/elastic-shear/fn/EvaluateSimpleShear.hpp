#pragma once

#include "elastic-shear/schema/SimpleShearInput.hpp"
#include "elastic-shear/schema/SimpleShearResponse.hpp"

#include <optional>

namespace derivean::simulation::elasticShear {

// Uniform linear elastic shear between parallel planes. The lateral quantities follow the sign of the load.
[[nodiscard]] std::optional<SimpleShearResponse> evaluateSimpleShear(SimpleShearInput input) noexcept;

} // namespace derivean::simulation::elasticShear
