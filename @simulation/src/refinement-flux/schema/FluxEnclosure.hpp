#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"

namespace derivean::simulation::transfer::detail {
struct FluxEnclosure {
    world::ExactMaterialFieldNumber lower{};
    world::ExactMaterialFieldNumber upper{};
};
} // namespace derivean::simulation::transfer::detail
