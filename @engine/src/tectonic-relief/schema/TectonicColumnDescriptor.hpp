#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Precomputed volume-conserving volcanic edifice descriptor derived strictly from PlanetaryMorphologyMemory.
struct TectonicColumnDescriptor {
    glm::dvec3 columnDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 volcanicVentDirectionUnit{0.0, 1.0, 0.0};
    double volcanicEdificeHeightMeters = 0.0;
    double volcanicConeRadiusMeters = 0.0;
    double volcanicCalderaRadiusMeters = 0.0;
    double volcanicVentTemperatureKelvin = 0.0;
    double cumulativeVolcanicVolumeCubicMeters = 0.0;
    bool isActivelyErupting = false;
};

} // namespace derivean::engine::tectonicRelief
