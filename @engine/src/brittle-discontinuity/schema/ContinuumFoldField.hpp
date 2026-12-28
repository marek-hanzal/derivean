#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Evaluated compressional fold warping of the 3D stratigraphic coordinate (Biot 1961; docs/credits.md).
struct ContinuumFoldField {
    double dominantWavelengthMeters = 8'000.0;
    double foldAmplitudeMeters = 0.0;
    double stratigraphicVerticalWarpMeters = 0.0;
    glm::dvec3 horizontalShorteningShiftMeters{0.0, 0.0, 0.0};
    double localLimbDipRadians = 0.0;
    double anticlinePhaseCosine = 0.0;
};

} // namespace derivean::engine::brittleDiscontinuity
