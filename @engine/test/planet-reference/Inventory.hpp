#pragma once
#include "Study.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::planetReference {
struct Inventory {
    double ironKilograms;
    double silicateKilograms;
    double volumeCubicMeters;
    double internalJoules;
    double potentialJoules;
    double kineticJoules;
};

[[nodiscard]] Inventory measureInventory(const world::MatterView& matter, std::span<const ThermodynamicState> material,
                                         const GravityMechanics& mechanics);
void compareInventory(const Inventory& current, const Inventory& control);
} // namespace derivean::engine::test::planetReference
