#pragma once

#include <vector>

namespace derivean::simulation::floatingElasticStrip {

struct FloatingElasticStripResponse {
    std::vector<double> deflectionsMeters;
    // Signed longitudinal stress at the upper fibre of the interior curvature samples.
    // The lower fibre has opposite stress. Entries correspond to strip cells 1 through count - 2.
    std::vector<double> upperBendingStressPascals;
    double bendingEnergyJoules = 0.0;
    double buoyancyEnergyJoules = 0.0;
    double appliedWorkJoules = 0.0;
};

} // namespace derivean::simulation::floatingElasticStrip
