#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Local continuum strain, damage, and Lagrangian material origin driving 3D structural field evaluation.
struct TectonicStrainRegimeInput {
    glm::dvec3 crustMaterialOriginDirection{0.0, 1.0, 0.0};
    double elevationMeters = 0.0;
    double referenceDatumElevationMeters = 0.0;
    double planetRadiusMeters = referencePlanetRadiusMeters;
    std::uint64_t worldSeed = defaultStructuralSeed;
    glm::dvec3 principalStrikeUnitDirection{1.0, 0.0, 0.0};
    double strikeCoherenceFraction = 0.0;
    double signedHorizontalConvergencePerSecond = 0.0;
    double shearStrainRatePerSecond = 0.0;
    double brittleDamageFraction = 0.0;
    double crustalThicknessMeters = 35'000.0;
    double meltIntrusionPotentialFraction = 0.0;
    double effectiveLayerViscosityContrast = 25.0;
};

} // namespace derivean::engine::brittleDiscontinuity
