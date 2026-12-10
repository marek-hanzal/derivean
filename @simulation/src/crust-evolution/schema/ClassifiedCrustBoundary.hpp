#pragma once

#include "crust-evolution/schema/CrustBoundaryRole.hpp"

#include <cstdint>

namespace derivean::simulation::crustEvolution {

struct ClassifiedCrustBoundary {
    CrustBoundaryRole role = CrustBoundaryRole::Interior;
    std::int8_t subductingSide = 0;
};

} // namespace derivean::simulation::crustEvolution
