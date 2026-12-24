#pragma once

#include <vector>

namespace derivean::simulation::columnHydrosphere {

// Read-only steady-state hydrologic climate, catchment drainage, closed-basin evaporite, and terrestrial cryosphere
// equilibrium snapshot derived strictly from committed PlanetColumns state without mutating it.
struct ColumnHydrologicDrainageSnapshot {
    std::vector<float> grossPrecipitationMetersPerSecond;
    std::vector<float> potentialEvaporationMetersPerSecond;
    std::vector<float> netRunoffSurplusMetersPerSecond;
    std::vector<float> budykoAridityIndex;
    std::vector<float> catchmentAreaSquareMeters;
    std::vector<float> runoffDischargeCubicMetersPerSecond;
    std::vector<float> downhillFlowEast;
    std::vector<float> downhillFlowNorth;
    std::vector<float> closedBasinEvaporiteIndex;
    std::vector<float> equilibriumSnowIceFraction;
    std::vector<float> equilibriumGlacierFraction;
};

} // namespace derivean::simulation::columnHydrosphere
