#pragma once
#include "world-material/schema/MaterialPortion.hpp"

namespace derivean::simulation::motion {
struct PressureShare {
    world::MaterialPortion* portion{};
    double mass{};
    double energy{};
    double temperature{};
    double density{};
    double energyStep{};
    double pressureSlope{};
};
} // namespace derivean::simulation::motion
