#pragma once
#include "world-material/schema/MaterialPortion.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {

// Frozen primitive variables and one write-only conservative update.
struct FlowCell {
    world::MaterialPortion* portion{};
    double mass{};
    double density{};
    double innerRadius{};
    double outerRadius{};
    double sampleRadius{};
    double potential{};
    double specificTotalEnergy{};
    double pressureDeviation{};
    double impedance{};
    double viscosity{};
    world::Vector3Double velocity{};
    world::MaterialBalance change{};
    double mechanicalWork{};
    std::size_t mixture{};
};
} // namespace derivean::simulation::motion
