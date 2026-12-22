#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::simulation::columnMantle {

struct MantleEvolutionScratch {
    std::vector<double> chunkWeightedTemperature;
    std::vector<double> chunkSolidAngle;
    std::vector<double> temperatureAnomalyKelvin;
    std::vector<core::Vector3Double> mantleVelocityVectors;
    std::vector<double> chunkMaximumVelocity;
    std::vector<double> chunkMaximumTraction;
};

} // namespace derivean::simulation::columnMantle
