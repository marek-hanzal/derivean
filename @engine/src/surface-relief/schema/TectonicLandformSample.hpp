#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

// Canonical resolution-independent tectonic relief displacement, exact tangent slope gradient, and bedrock hints.
struct TectonicLandformSample {
    double elevationDeltaMeters = 0.0;
    double basinFloorOffsetMeters = 0.0;
    glm::dvec2 basinFloorOffsetGradientEastNorth{0.0, 0.0};
    glm::dvec2 analyticalGradientEastNorth{0.0, 0.0};
    float exposedBedrockBoost = 0.0f;
    float talusScreeHint = 0.0f;
    float fractureBrecciaWeight = 0.0f;
};

} // namespace derivean::engine::surfaceExplorer
