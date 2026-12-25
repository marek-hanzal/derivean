#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

// Canonical LOD-independent fluvial valley, terraced canyon, glacial U-trough, and hillslope caprock/talus sample.
struct FluvialCanyonSample {
    double elevationDeltaMeters = 0.0;
    glm::dvec2 analyticalGradientEastNorth{0.0, 0.0};
    glm::dvec2 stratigraphicBenchGradientEastNorth{0.0, 0.0};
    double valleyFloorFlattening = 0.0;
    glm::dvec2 valleyFloorFlatteningGradientEastNorth{0.0, 0.0};
    double appliedAggradationWeight = 0.0;
    float canyonWallExposure = 0.0f;
    float riparianWetnessBoost = 0.0f;
    float alluvialFloorWeight = 0.0f;
    float talusApronWeight = 0.0f;
    float sedimentaryBedResistance = 0.5f;
};

} // namespace derivean::engine::surfaceExplorer
