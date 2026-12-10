#pragma once

#include "parallel-thermoelastic-strips/fn/EvaluateParallelThermoelasticStrips.hpp"
#include "post-impact-lid-strain/fn/MeasureMeanLidFreeStrain.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>

namespace derivean::simulation::postImpact {

[[nodiscard]] inline parallelThermoelasticStrips::ParallelThermoelasticStripLoad measurePostImpactLidBoundaryLoad(
    std::span<const thermoelasticStrip::ThermalStrainSample> first,
    std::span<const thermoelasticStrip::ThermalStrainSample> second) noexcept {
    if (first.empty() || second.empty()) {
        return {};
    }
    const double sharedDepthMeters = std::min(first.back().depthMeters, second.back().depthMeters);
    if (sharedDepthMeters <= 0.0) {
        return {};
    }
    return parallelThermoelasticStrips::evaluateParallelThermoelasticStrips(
        sharedDepthMeters, measureMeanLidFreeStrain(first, sharedDepthMeters),
        measureMeanLidFreeStrain(second, sharedDepthMeters),
        silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin);
}

} // namespace derivean::simulation::postImpact
