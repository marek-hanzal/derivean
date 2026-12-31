#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::multiscaleField {

// Macro-scale (~20-80 km) structural grain, convergent belt envelope, and watershed convergence field sample.
struct RegionalFieldSample {
    core::Vector3Double strikeDirectionTangent{1.0, 0.0, 0.0};
    double orogenicBeltEnvelope = 0.0;
    double watershedConvergenceFactor = 0.0;
    double macroStructuralIntensity = 0.0;

    bool operator==(const RegionalFieldSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
