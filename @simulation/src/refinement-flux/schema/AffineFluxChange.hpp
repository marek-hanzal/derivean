#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"

namespace derivean::simulation::transfer::detail {
struct AffineFluxChange {
    world::ExactMaterialFieldNumber amount{};
    world::ExactMaterialFieldNumber absoluteContributions{};
    world::ExactPosition gradient{};
    world::ExactPosition firstMoment{};
};
} // namespace derivean::simulation::transfer::detail
