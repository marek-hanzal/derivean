#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Deterministic edge-aligned tectonic and volcanic surface refinement evaluated at a surface unit direction.
// Never mutates authoritative fluid-solver temperatures: volcanicVentTemperatureKelvin is strictly renderer-side.
struct TectonicReliefSample {
    double elevationOffsetMeters = 0.0;
    float volcanicVentTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoScale{1.0f, 1.0f, 1.0f};
    bool hasOverhang = false;
    double overhangFloorOffsetMeters = 0.0;
    double overhangCeilingOffsetMeters = 0.0;
};

} // namespace derivean::engine::tectonicRelief
