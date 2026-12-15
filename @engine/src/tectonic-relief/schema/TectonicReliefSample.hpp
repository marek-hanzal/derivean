#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Deterministic world-space multi-scale tectonic refinement evaluated at a surface unit direction.
struct TectonicReliefSample {
    double elevationOffsetMeters = 0.0;
    float temperatureOffsetKelvin = 0.0f;
    float minimumCalderaTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoScale{1.0f, 1.0f, 1.0f};
    bool hasOverhang = false;
    double overhangFloorOffsetMeters = 0.0;
    double overhangCeilingOffsetMeters = 0.0;
};

} // namespace derivean::engine::tectonicRelief
