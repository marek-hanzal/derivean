#pragma once
#include "matter-query/schema/VolumeReading.hpp"

namespace derivean::engine::planetView {
struct NeighborhoodReading {
    double halfWidthMeters;
    world::VolumeReading volume;
    std::optional<double> massWeightedTemperatureKelvin;
    std::optional<double> occupiedVolumeWeightedPressurePascals;
    std::optional<double> liquidMassKilograms;
    std::optional<double> liquidMassPercent;
    std::vector<world::ComponentMass> liquidComponents;
};
} // namespace derivean::engine::planetView
