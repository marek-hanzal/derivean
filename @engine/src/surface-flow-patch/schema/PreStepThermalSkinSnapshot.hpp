#pragma once

#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Reusable per-substep pre-advection thermal skin snapshot avoiding per-frame allocations.
struct PreStepThermalSkinSnapshot {
    std::vector<double> surfaceElevationsMeters;
    std::vector<double> mobileVolumesCubicMeters;
    std::vector<double> densitiesKilogramsPerCubicMeter;
    std::vector<double> skinEnergyAnomaliesJoules;
    double domainSkinAdvectionMobility = 1.0;
    std::vector<double> cellOutflowVolumesCubicMeters;
    std::vector<double> advectedSkinAnomaliesJoules;
    std::vector<double> edgeTransferredSkinEnergiesJoules;
    std::vector<double> cellBoundarySkinEnergyDeltasJoules;
    std::vector<double> cellEastVelocitiesMetersPerSecond;
    std::vector<double> cellSouthVelocitiesMetersPerSecond;
};

} // namespace derivean::engine::surfaceFlowPatch
