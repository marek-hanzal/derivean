#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::multiscaleField {

// Sparse preserved impact structure sample evaluated over dry, tectonically quiescent continental shields.
struct PreservedImpactBasinSample {
    double preservedImpactBasinWeight = 0.0;
    double preservedImpactBasinRadiusMeters = 0.0;
    double preservedImpactBasinRadialNormalized = 1.0;
    core::Vector3Double preservedImpactBasinOffsetTangent{0.0, 0.0, 0.0};

    bool operator==(const PreservedImpactBasinSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
