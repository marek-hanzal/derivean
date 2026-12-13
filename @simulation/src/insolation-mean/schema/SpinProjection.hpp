#pragma once

#include <vector>

namespace derivean::simulation::insolation {

// A dimensionless angular integral. Only panel width and tilt enter
// this part of the mean, even when distance and luminosity evolve.
struct SpinProjection {
    double obliquityRadians{};
    std::vector<double> fractions;
};

} // namespace derivean::simulation::insolation
