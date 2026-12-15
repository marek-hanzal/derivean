#pragma once

#include "crustal-tectonics/schema/FaultRegime.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Precomputed regional tectonic, volcanic, and solidified-crust descriptor for a single Voronoi column.
struct TectonicColumnDescriptor {
    simulation::crustalTectonics::FaultRegime faultRegime = simulation::crustalTectonics::FaultRegime::none;
    glm::dvec3 columnDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 strikeDirectionUnit{1.0, 0.0, 0.0};
    glm::dvec3 dipDirectionUnit{0.0, 0.0, 1.0};
    glm::dvec3 volcanicVentDirectionUnit{0.0, 1.0, 0.0};
    double faultDipRadians = 0.0;
    double faultDipTangent = 0.0;
    double thrustIntensity = 0.0;
    double riftIntensity = 0.0;
    double strikeSlipIntensity = 0.0;
    double relictReliefIntensity = 0.0;
    double volcanicEdificeHeightMeters = 0.0;
    double volcanicConeRadiusMeters = 0.0;
    double volcanicCalderaRadiusMeters = 0.0;
    double volcanicEruptionIntensity = 0.0;
    double solidCrustDuneAmplitudeMeters = 0.0;
    double basaltCompositionFactor = 0.0;
};

} // namespace derivean::engine::tectonicRelief
