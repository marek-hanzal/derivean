#pragma once

#include "ocean/fn/Marine.hpp"

#include <span>

namespace derivean::ocean {

struct SeaLevelInput {
    const grid::IcoGrid& grid;
    std::span<const float> elevation;
    OceanState& ocean;
    FreshwaterStorage freshwater;
    double runningWaterM3{};
    double waterInventoryM3{};
    // Empty when primordialMafic is present; otherwise felsic volume per cell selects marine seeds.
    std::span<const double> nonPrimordialFelsic{};
};

// Conserves the shared liquid inventory across the ocean, marine pools and standing lakes.
// The intermediate geological stages need water heads without the live astronomical tide moments.
void solveSeaLevel(const SeaLevelInput& input, bool calculateTides = true);

} // namespace derivean::ocean
