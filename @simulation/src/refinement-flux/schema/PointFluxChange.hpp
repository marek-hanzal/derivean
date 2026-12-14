#pragma once
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/ComponentFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <array>
#include <cstdint>
#include <map>

namespace derivean::simulation::transfer::detail {
struct PointFluxChange {
    RefinementFluxBasis basis;
    std::map<std::uint32_t, ComponentFluxChange> components;
    std::array<AffineFluxChange, 3> momentum;
    AffineFluxChange internalEnergy;
    AffineFluxChange kineticEnergy;
};
} // namespace derivean::simulation::transfer::detail
