#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::multiscaleField {

// Macro-scale (~20-80 km) structural grain, convergent belt envelope, watershed convergence,
// planetary prevailing wind circulation, and sparse preserved impact structure field sample.
struct RegionalFieldSample {
    core::Vector3Double strikeDirectionTangent{1.0, 0.0, 0.0};
    double orogenicBeltEnvelope = 0.0;
    double watershedConvergenceFactor = 0.0;
    double macroStructuralIntensity = 0.0;
    core::Vector3Double prevailingWindTangent{1.0, 0.0, 0.0};
    double prevailingWindEastComponent = 0.0;
    double prevailingWindNorthComponent = 0.0;
    double prevailingWindSpeedMetersPerSecond = 0.0;
    double preservedImpactBasinWeight = 0.0;
    double preservedImpactBasinRadiusMeters = 0.0;
    double preservedImpactBasinRadialNormalized = 1.0;
    core::Vector3Double preservedImpactBasinOffsetTangent{0.0, 0.0, 0.0};

    bool operator==(const RegionalFieldSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
