#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct RadiativeJumpUniforms {
    std::uint32_t elementCount = 0U;
    float jumpDeltaSeconds = 0.0f;
    float spaceBackgroundTemperatureKelvin = 2.7255f;
    float thermalMixedLayerReferenceDepthMeters = 2000.0f;
};

} // namespace derivean::render::simulation
