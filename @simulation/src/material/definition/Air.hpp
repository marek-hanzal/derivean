#pragma once

#include "material/type/MaterialDefinition.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition Air{
    .name = "Air",
    .phase = Phase::Gas,
    .origin = Origin::Void,
    .color = 0x000000,
    .roughness = 1.0f,
    .thermalConductivity = 0.026f,
    .heatCapacity = 1005.0f,
};

} // namespace derivean::material::definition
