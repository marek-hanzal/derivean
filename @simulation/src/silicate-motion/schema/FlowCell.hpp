#pragma once
#include "world-material/schema/MaterialBlock.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <span>

namespace derivean::simulation::motion {

// Frozen primitive variables and one write-only conservative update.
struct FlowCell {
    world::MaterialBlock* plane{};
    world::VolumeAddress address{};
    std::span<world::MaterialPortion> stock{};
    world::MaterialBalance initial{};
    double mass{};
    double density{};
    double innerRadius{};
    double outerRadius{};
    double sampleRadius{};
    double potential{};
    double pressureDeviation{};
    double impedance{};
    double viscosity{};
    world::Vector3Double velocity{};
    world::MaterialBalance change{};
    double mechanicalWork{};
    std::size_t depth{};
    std::size_t radialBatch{};
    std::size_t firstDelivery{};
    std::size_t firstRadialDelivery{};
};
} // namespace derivean::simulation::motion
