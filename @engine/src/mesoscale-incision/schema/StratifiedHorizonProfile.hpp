#pragma once

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonDescriptor.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::mesoscaleIncision {

// Ordered vertical stack of conserved stratigraphic horizons (index 0 = deepest basement, horizonCount - 1 = top)
// with optional regional bedding tilt gradients.
struct StratifiedHorizonProfile {
    double baseElevationMeters = 0.0;
    double beddingDipGradientEast = 0.0;
    double beddingDipGradientNorth = 0.0;
    std::uint32_t horizonCount = 0U;
    std::array<StratifiedHorizonDescriptor, maximumStratigraphicHorizonsPerColumn> horizons{};
};

} // namespace derivean::engine::mesoscaleIncision
