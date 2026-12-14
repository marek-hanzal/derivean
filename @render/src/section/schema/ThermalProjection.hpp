#pragma once
#include "material/schema/LinearRgbColor.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <memory>

namespace derivean::render {
// Derived display data. Point indices are meaningful only within the retained field object.
struct ThermalProjection {
    std::shared_ptr<const world::MaterialFields> fields;
    std::vector<simulation::material::LinearRgbColor> blackbodyRadiances;
};
} // namespace derivean::render
