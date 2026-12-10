#pragma once

#include <cstdint>

namespace derivean::simulation::secularThermal {

// Compact 32-byte edge connectivity and metric record fitting inside CPU L2 cache during
// finite-volume advection, velocity reconstruction, and lateral diffusion loops.
struct CompactConvectionEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeGeometryRatio = 0.0;
    double edgeLengthMeters = 0.0;
    double inverseCenterDistancePerMeter = 0.0;
};

} // namespace derivean::simulation::secularThermal
