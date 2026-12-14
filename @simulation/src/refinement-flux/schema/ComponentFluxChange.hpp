#pragma once
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include <array>
#include <map>

namespace derivean::simulation::transfer::detail {
struct ComponentFluxChange {
    AffineFluxChange affine;
    std::map<time::ExactSeconds, std::array<world::ExactMaterialFieldNumber, 4>> cornerRateChanges;
};
} // namespace derivean::simulation::transfer::detail
