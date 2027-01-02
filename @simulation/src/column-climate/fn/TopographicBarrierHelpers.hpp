#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnClimate::detail {

// Symmetric edge barometric topographic barrier attenuation exp(-max(0, max(z_a, z_b) - z_sea - 500 m) / H_barrier)
// clamped to [minimumAttenuation, 1.0] (Peixoto & Oort 1992; Smith & Barstad 2004). Endpoint-swap invariance
// preserves strict M-matrix positivity and exact mass/energy conservation without double-penalizing coastal steps.
[[nodiscard]] inline double evaluateTopographicBarrierAttenuation(double firstElevationMeters,
                                                                  double secondElevationMeters,
                                                                  double seaLevelReferenceMeters,
                                                                  double barrierHeightScaleMeters,
                                                                  double minimumAttenuation) noexcept {
    const double barrierHeightMeters =
        std::max(0.0, std::max(firstElevationMeters, secondElevationMeters) - seaLevelReferenceMeters -
                          topographicBarrierLowlandOffsetMeters);
    if (!(barrierHeightMeters > 0.0)) {
        return 1.0;
    }
    const double exponent = -(barrierHeightMeters / std::max(barrierHeightScaleMeters, 1.0));
    if (!std::isfinite(exponent)) {
        return minimumAttenuation;
    }
    return std::clamp(std::exp(exponent), minimumAttenuation, 1.0);
}

[[nodiscard]] inline double evaluateMoistureTopographicBarrierAttenuation(double firstElevationMeters,
                                                                          double secondElevationMeters,
                                                                          double seaLevelReferenceMeters,
                                                                          bool isotropicControl) noexcept {
    if (isotropicControl) {
        return 1.0;
    }
    return evaluateTopographicBarrierAttenuation(firstElevationMeters, secondElevationMeters, seaLevelReferenceMeters,
                                                 moistureTopographicBarrierHeightScaleMeters,
                                                 moistureTopographicBarrierMinimumAttenuation);
}

[[nodiscard]] inline double evaluateThermalEdgeDiffusionScale(double baroclinicThermalEdgeDiffusivityScale,
                                                              double firstElevationMeters, double secondElevationMeters,
                                                              double seaLevelReferenceMeters,
                                                              bool uniformInsolationControl) noexcept {
    if (uniformInsolationControl) {
        return 1.0;
    }
    return baroclinicThermalEdgeDiffusivityScale *
           evaluateTopographicBarrierAttenuation(firstElevationMeters, secondElevationMeters, seaLevelReferenceMeters,
                                                 thermalTopographicBarrierHeightScaleMeters,
                                                 thermalTopographicBarrierMinimumAttenuation);
}

} // namespace derivean::simulation::columnClimate::detail
