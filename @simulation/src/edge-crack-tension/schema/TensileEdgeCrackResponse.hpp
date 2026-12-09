#pragma once

#include <optional>

namespace derivean::simulation::edgeCrackTension {

struct TensileEdgeCrackResponse {
    double initialDepthMeters;
    double finalDepthMeters;
    double initialIntensityPascalRootMeters;
    std::optional<double> criticalDepthMeters;
    double externalWorkJoules = 0.0;
    double elasticEnergyIncreaseJoules = 0.0;
    double fractureWorkJoules = 0.0;
    double excessReleaseJoules = 0.0;
};

} // namespace derivean::simulation::edgeCrackTension
