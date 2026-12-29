#pragma once

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Continuous scalable detail budget in [0.0, 1.0] driving 3D local feature sculpting and micro-clutter instance
// density.
struct ArchetypeDetailBudget {
    double detailBudget = 1.0;
    double distanceMeters = 0.0;
    std::uint32_t bandIndex = 0U;
    double horizontalFilterWidthMeters = 0.25;

    bool operator==(const ArchetypeDetailBudget&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
