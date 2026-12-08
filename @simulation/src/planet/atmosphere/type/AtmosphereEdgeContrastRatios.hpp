#pragma once

namespace derivean::simulation::planet {

// Minimum pairwise hydrostatically reconstructed pressure ratios (min / max in [0, 1]) across SCVT edges.
struct AtmosphereEdgeContrastRatios {
    double minimumTotalPressureRatio = 1.0;
    double minimumLowerPressureRatio = 1.0;
    double minimumUpperPressureRatio = 1.0;
};

} // namespace derivean::simulation::planet
