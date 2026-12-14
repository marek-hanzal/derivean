#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"

namespace derivean::simulation::transfer::detail {
struct AffineFluxChange {
    world::ExactMaterialFieldNumber amount{};
    world::ExactMaterialFieldNumber absoluteContributions{};
    world::ExactPosition gradient{};
};
} // namespace derivean::simulation::transfer::detail
