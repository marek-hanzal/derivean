#pragma once
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include <array>
#include <cstdint>
#include <map>

namespace derivean::simulation::transfer::detail {
struct PointFluxChange {
    std::map<std::uint32_t, AffineFluxChange> components;
    std::array<AffineFluxChange, 3> momentum;
    AffineFluxChange internalEnergy;
    AffineFluxChange kineticEnergy;

    bool operator==(const PointFluxChange&) const = default;
};
} // namespace derivean::simulation::transfer::detail
