#pragma once

#include <vector>

namespace derivean::simulation::columnHydrosphere {

// Read-only all-column 10 m planetary surface wind snapshot covering both subaerial land and ocean columns.
// Strictly zero across all columns whenever enableAtmosphere is false or surfacePressurePascals <= 0.
struct PlanetarySurfaceWindField {
    double meanSurfaceTemperatureKelvin = 0.0;
    double referenceLandWindSpeedMetersPerSecond = 0.0;
    double referenceOceanWindSpeedMetersPerSecond = 0.0;
    std::vector<float> windEastMetersPerSecond;
    std::vector<float> windNorthMetersPerSecond;
    std::vector<float> windSpeedTenMetersPerSecond;
};

} // namespace derivean::simulation::columnHydrosphere
