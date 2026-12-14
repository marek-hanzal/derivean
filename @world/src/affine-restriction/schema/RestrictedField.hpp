#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include <array>

namespace derivean::world {
struct RestrictedField {
    double integral;
    std::array<ExactMaterialFieldNumber, 4> sourceValues;
    ExactMaterialFieldNumber densityShift;
};
} // namespace derivean::world
