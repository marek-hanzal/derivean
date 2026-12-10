#pragma once

#include "thermoelastic-strip/schema/ThermalStrainSample.hpp"

#include <cmath>
#include <numeric>
#include <span>

namespace derivean::simulation::postImpact {

// Precondition: the samples run from the surface to at least solidDepthMeters.
[[nodiscard]] inline double measureMeanLidFreeStrain(std::span<const thermoelasticStrip::ThermalStrainSample> samples,
                                                     double solidDepthMeters) noexcept {
    double integratedStrainMeters = 0.0;
    for (std::size_t index = 1U; index < samples.size(); ++index) {
        const auto& outer = samples[index - 1U];
        const auto& inner = samples[index];
        if (inner.depthMeters >= solidDepthMeters) {
            const double segmentMeters = solidDepthMeters - outer.depthMeters;
            const double strainAtDepth = std::lerp(outer.stressFreeStrain, inner.stressFreeStrain,
                                                   segmentMeters / (inner.depthMeters - outer.depthMeters));
            integratedStrainMeters += segmentMeters * std::midpoint(outer.stressFreeStrain, strainAtDepth);
            break;
        }
        integratedStrainMeters +=
            (inner.depthMeters - outer.depthMeters) * std::midpoint(outer.stressFreeStrain, inner.stressFreeStrain);
    }
    return integratedStrainMeters / solidDepthMeters;
}

} // namespace derivean::simulation::postImpact
