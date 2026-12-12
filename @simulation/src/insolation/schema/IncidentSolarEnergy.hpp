#pragma once

#include <vector>

namespace derivean::simulation::insolation {

// Area means for the last committed interval only, before any losses.
struct IncidentSolarEnergy {
    double durationSeconds = 0.0;
    std::vector<double> joulesPerSquareMeter;
};

} // namespace derivean::simulation::insolation
