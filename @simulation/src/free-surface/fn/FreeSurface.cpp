#include "free-surface/fn/FreeSurface.hpp"

#include "free-surface/fn/SurfaceInputs.hpp"

#include <cmath>

namespace derivean::simulation::planet {

std::optional<double> surfaceHeightMeters(double referenceRadiusMeters, double cellAreaSquareMeters,
                                          double densityKilogramsPerCubicMeter, double massChangeKilograms) {
    if (!positiveFinite(referenceRadiusMeters) || !positiveFinite(cellAreaSquareMeters) ||
        !positiveFinite(densityKilogramsPerCubicMeter) || !std::isfinite(massChangeKilograms)) {
        return {};
    }
    // Factor (r/R)^3 - 1. Never subtract two radii that round to the same value.
    const double thickness = massChangeKilograms / densityKilogramsPerCubicMeter / cellAreaSquareMeters;
    const double volumeRatio = 1. + 3. * thickness / referenceRadiusMeters;
    if (!positiveFinite(volumeRatio)) {
        return {};
    }
    const double ratio = std::cbrt(volumeRatio);
    return 3. * thickness / (1. + ratio * (1. + ratio));
}

} // namespace derivean::simulation::planet
