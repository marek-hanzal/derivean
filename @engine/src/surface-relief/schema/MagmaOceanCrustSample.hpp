#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct MagmaOceanCrustSample {
    double elevationDeltaMeters = 0.0;
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.052f, 0.048f, 0.045f};
    float crustActivityWeight = 0.0f;
    float exposedMagmaFraction = 0.0f;
    glm::vec3 unblendedCrustAlbedoRgb{0.048f, 0.045f, 0.043f};
    float moltenPlateWeight = 0.0f;
};

} // namespace derivean::engine::surfaceExplorer
