#pragma once

namespace derivean::render::world {

struct SurfaceFlashlightBeam {
    float power = 0.0f;
    float rangeMeters = 0.0f;
    float innerCosine = 0.95f;
    float outerCosine = 0.82f;
    float referenceDistanceMeters = 12.0f;
};

} // namespace derivean::render::world
