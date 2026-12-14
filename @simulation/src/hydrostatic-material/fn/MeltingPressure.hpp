#pragma once
#include "hydrostatic/schema/MaterialRequest.hpp"
#include <optional>

namespace derivean::simulation::hydrostatic {
// An estimate for a constrained radial shell. The caller must enforce every constraint at this pressure.
[[nodiscard]] std::optional<double> meltingPressurePascals(const MaterialRequest& request);
} // namespace derivean::simulation::hydrostatic
