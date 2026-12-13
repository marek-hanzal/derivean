#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Accepted entry through a single side, already in the lateral upper flux.
struct ThrustTransfer {
    std::uint32_t hostCellIndex{};
    unsigned hostSide{};
    std::uint32_t sourceCellIndex{};
    world::QuantityCount massCounts{};
    world::QuantityCount energyCounts{};
    double shorteningMeters{};
    double slidingMeters{};
    double compressionPascals{};
    double failureDepthMeters{};
    double densityContrastKilogramsPerCubicMeter{};
    double bendingResistanceNewtonsPerMeter{};

    bool operator==(const ThrustTransfer&) const = default;
};

} // namespace derivean::simulation::planet
