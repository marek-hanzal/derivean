#pragma once

#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyCellState.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

// Authoritative planetary topography, Moho structure, and area-weighted hypsometry state on the SCVT mesh.
struct PlanetaryIsostasyPlanetState {
    std::vector<PlanetaryIsostasyCellState> cells;

    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    // Area-weighted global mean solid-surface elevation [m]; conserved at 0.0 m (volume-conserving datum).
    double meanElevationMeters = 0.0;
    double meanOceanicElevationMeters = 0.0;
    double meanContinentalElevationMeters = 0.0;
    double meanMohoDepthMeters = 0.0;
    double maximumMohoDepthMeters = 0.0;
    double oceanicModalElevationMeters = 0.0;
    double continentalModalElevationMeters = 0.0;
    double hypsometricBimodalitySeparationMeters = 0.0;
    double maximumIsostaticDisequilibriumMeters = 0.0;
    std::array<double, hypsometricHistogramBinCount> hypsometricAreaFractions{};
};

} // namespace derivean::simulation::planetaryIsostasy
