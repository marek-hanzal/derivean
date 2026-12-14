#pragma once
#include "matter-field/schema/ComponentDensity.hpp"
#include <vector>

namespace derivean::simulation::spatialThermal {
struct LocalThermalState {
    double temperatureKelvin;
    double pressurePascals;
    // Local phase densities in kg/m³ of occupied material, by component key.
    std::vector<world::ComponentDensity> liquidComponents;
};
} // namespace derivean::simulation::spatialThermal
