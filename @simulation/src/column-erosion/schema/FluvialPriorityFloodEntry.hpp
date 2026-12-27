#pragma once

#include <cstdint>

namespace derivean::simulation::columnErosion {

// Priority-Flood min-heap entry for deterministic depression spill-over routing.
struct FluvialPriorityFloodEntry {
    double filledElevationMeters = 0.0;
    std::uint32_t cellIndex = 0U;
};

} // namespace derivean::simulation::columnErosion
