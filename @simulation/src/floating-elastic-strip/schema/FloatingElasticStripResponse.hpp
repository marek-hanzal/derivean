#pragma once

#include <vector>

namespace derivean::simulation::floatingElasticStrip {

struct FloatingElasticStripResponse {
    std::vector<double> deflectionsMeters;
    double bendingEnergyJoules = 0.0;
    double buoyancyEnergyJoules = 0.0;
    double appliedWorkJoules = 0.0;
};

} // namespace derivean::simulation::floatingElasticStrip
