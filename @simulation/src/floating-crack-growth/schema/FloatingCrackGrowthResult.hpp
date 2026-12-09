#pragma once

#include <vector>

namespace derivean::simulation::floatingCrackGrowth {

struct FloatingCrackGrowthResult {
    enum class Status { NoOpeningLoad, BelowThreshold, IncrementLimited, AtFitLimit };
    Status status = Status::NoOpeningLoad;
    double initialDepthMeters = 0.0;
    double finalDepthMeters = 0.0;
    double initialIntensityPascalRootMeters = 0.0;
    double finalIntensityPascalRootMeters = 0.0;
    double initialStiffnessScale = 1.0;
    double finalStiffnessScale = 1.0;
    // Signed stress change at upper faces in interior cells, from the initial flaw to the final one.
    std::vector<double> upperStressChangePascals;
    double waveWorkJoules = 0.0;
    double storedEnergyChangeJoules = 0.0;
    double fractureWorkJoules = 0.0;
    double excessReleaseJoules = 0.0;
    double energyResidualJoules = 0.0;
};

} // namespace derivean::simulation::floatingCrackGrowth
