#pragma once
#include "matter-query/schema/VolumeReading.hpp"
#include <optional>
#include <vector>

namespace derivean::simulation::spatialThermal {
struct ThermalVolumeReading {
    world::VolumeReading matter;
    // Kilograms of liquid inside the box by component key, in ascending order.
    std::vector<world::ComponentMass> liquidComponents;
    // Both means are absent in vacuum. See occupiedMeanDensityKilogramsPerCubicMeter for material density.
    std::optional<double> massWeightedTemperatureKelvin;
    std::optional<double> volumeWeightedPressurePascals;
};
} // namespace derivean::simulation::spatialThermal
