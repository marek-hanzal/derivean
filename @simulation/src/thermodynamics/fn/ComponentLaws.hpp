#pragma once
#include "thermodynamics/schema/ComponentLaw.hpp"

namespace derivean::simulation::thermodynamics {
[[nodiscard]] ComponentLaw ironLaw();
[[nodiscard]] ComponentLaw forsteriteLaw();
} // namespace derivean::simulation::thermodynamics
