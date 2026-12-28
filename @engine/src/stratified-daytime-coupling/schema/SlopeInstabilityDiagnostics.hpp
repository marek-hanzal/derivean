#pragma once

#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Stability and detachment telemetry emitted by one Iverson slope-instability stage.
struct SlopeInstabilityDiagnostics {
    std::uint64_t detachedColumnCount = 0U;
    double movedSolidMassKilograms = 0.0;
    double minimumFactorOfSafety = std::numeric_limits<double>::infinity();
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
