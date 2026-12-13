#pragma once
#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {

// Inventories above and below one square metre. Rock energy uses the #433 datum.
struct SurfacePair {
    chemistry::ElementMasses rockElements{};
    double rockEnthalpyJoules{};
    AtmosphereColumn column{};
};
} // namespace derivean::simulation::atmosphere
