#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetConfiguration {
    std::uint64_t randomSeed = 42ULL;
    // Geodesic icosahedron subdivision level (5 => 10,242 Voronoi cells, ~223 km spacing; 4 => 2,562 cells).
    std::uint32_t subdivisionLevel = 5U;
    std::uint32_t lloydRelaxationIterations = 24U;

    // Mean Earth reference parameters (Moritz 2000, GRS80).
    double planetRadiusMeters = 6371000.0;
    double surfaceGravityMetersPerSecondSquared = 9.80665;

    // Year-0 post-Theia terrestrial magma ocean baseline (Solomatov 2000; Elkins-Tanton 2012).
    double referenceMagmaDepthMeters = 2000.0;
    double initialMeanTemperatureKelvin = 2250.0;
    double initialWaveAmplitudeMeters = 45.0;
    double initialTemperatureAnomalyKelvin = 280.0;

    // Dimensionless quadratic basal turbulent drag coefficient for deep magma ocean flow.
    double turbulentBasalDragCoefficient = 0.0025;
    double maximumCourantNumber = 0.42;
};

} // namespace derivean::simulation::planet
