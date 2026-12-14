#pragma once
#include "hydrostatic/schema/MaterialResponse.hpp"
#include "hydrostatic/schema/RadialLayer.hpp"

namespace derivean::simulation::hydrostatic {
// Private to one sweep. The iteration owns the layer for the duration of both integrations.
struct ShellTrial {
    double interiorMassKilograms{};
    double targetPressurePascals{};
    const RadialLayer* layer{};
    decltype(MaterialResponse::differentPhase) differentPhase{};
};
} // namespace derivean::simulation::hydrostatic
