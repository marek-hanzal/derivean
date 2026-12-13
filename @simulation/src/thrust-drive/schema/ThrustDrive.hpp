#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planet {

// The full accepted mass bounds the portion that can enter beneath the host.
// Sliding follows the canonical contact frame regardless of transfer direction.
struct ThrustDrive {
    std::size_t edgeIndex{};
    std::uint32_t hostCellIndex{};
    unsigned hostSide{};
    std::uint32_t sourceCellIndex{};
    world::QuantityCount acceptedMassCounts{};
    double edgeLengthMeters{};
    double shorteningMeters{};
    double slidingMeters{};
    double compressionPascals{};
    double densityContrastKilogramsPerCubicMeter{};
    double connectedFraction{};
    double viscosityPascalSeconds{};
    double thicknessMeters{};
};

} // namespace derivean::simulation::planet
