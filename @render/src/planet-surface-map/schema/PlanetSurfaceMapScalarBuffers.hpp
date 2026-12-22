#pragma once

#include <vector>

namespace derivean::render::world {

// Optional per-column scalar buffers extracted during parallel planet surface map packing for diagnostic layers.
struct PlanetSurfaceMapScalarBuffers {
    std::vector<double> temperaturesKelvin;
    std::vector<double> surfaceHeatFluxesWattsPerSquareMeter;
    std::vector<double> ironFractions;
    std::vector<double> pressuresBars;
    std::vector<double> densitiesKilogramsPerCubicMeter;
    std::vector<double> liquidFractions;
    std::vector<double> gravitiesMetersPerSecondSquared;
};

} // namespace derivean::render::world
