#pragma once

namespace derivean::simulation::edgeCrackTension {

struct RestrainedTensileEdgeCrackResponse {
    enum class Status { Held, Arrested, FitLimit };

    Status status;
    double initialDepthMeters;
    double finalDepthMeters;
    double finalDepthFraction;
    double initialIntensityPascalRootMeters;
    double finalIntensityPascalRootMeters;
    double initialOpeningForceNewtons;
    double forceDropNewtons = 0.0;
    double elasticEnergyReleasedJoules = 0.0;
    double fractureWorkJoules = 0.0;
    double excessReleaseJoules = 0.0;
};

} // namespace derivean::simulation::edgeCrackTension
