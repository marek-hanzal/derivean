#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <vector>

namespace derivean::simulation::secularThermal {

// Evaluates annual-mean obliquity insolation weights (Berger 1978) on every SCVT cell via
// 32-point orbital quadrature, normalized so the area-weighted planetary mean equals 1 / 4.
[[nodiscard]] std::vector<double> computeAnnualInsolationWeights(const sphere::VoronoiSphereGrid& grid,
                                                                 double axialObliquityRadians);

} // namespace derivean::simulation::secularThermal
