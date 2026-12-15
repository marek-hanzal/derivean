#pragma once

#include "crustal-tectonics/schema/FaultRegime.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Precomputed single-boundary fault descriptor aligned strictly to one real Voronoi sphere edge.
struct TectonicEdgeDescriptor {
    simulation::crustalTectonics::FaultRegime dominantRegime = simulation::crustalTectonics::FaultRegime::none;
    glm::dvec3 midpointUnit{0.0, 1.0, 0.0};
    glm::dvec3 tangentUnit{1.0, 0.0, 0.0};
    glm::dvec3 normalUnit{0.0, 0.0, 1.0};
    double halfLengthMeters = 0.0;
    double outerHalfWidthMeters = 0.0;
    double ridgeAmplitudeMeters = 0.0;
    double startVertexAmplitudeMeters = 0.0;
    double endVertexAmplitudeMeters = 0.0;
    double arcBowMeters = 0.0;
    double faultDipRadians = 0.0;
    double faultDipTangent = 0.0;
    double thrustOverhangWidthMeters = 0.0;
    bool startConnected = false;
    bool endConnected = false;
};

} // namespace derivean::engine::tectonicRelief
