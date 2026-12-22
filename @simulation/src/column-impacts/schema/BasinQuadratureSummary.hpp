#pragma once

namespace derivean::simulation::columnImpacts {

// Integrated negative/positive footprint volume and heat/accretion weight totals from Voronoi fan quadrature.
struct BasinQuadratureSummary {
    double negativeVolumeCubicMeters = 0.0;
    double positiveVolumeCubicMeters = 0.0;
    double accretionWeightSum = 0.0;
    double meltWeightSum = 0.0;
};

} // namespace derivean::simulation::columnImpacts
