#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Declarative parameters for Layer 4 steep-wall weathering overlays (vertical runoff patina, manganese varnish).
struct SteepWallWeatheringSpecification {
    double upwardNormalCosine = 1.0;
    double steepSlopeLowerCosine = 0.45;
    double steepSlopeUpperCosine = 0.78;
    double verticalZoneGate = 1.0;
    double patinaIntensity = 0.0;
    glm::vec3 patinaAlbedoLinear{0.088f, 0.084f, 0.078f};
    bool useMultiplicativeDarkening = false;
    float primaryStrength = 0.72f;
    float extraSteepDarkening = 0.0f;
    float maximumDarkeningFraction = 0.72f;
};

} // namespace derivean::engine::terrainArchetypes::detail
