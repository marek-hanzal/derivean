#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct RadiativeJumpUniforms {
    std::uint32_t elementCount = 0U;
    float jumpDeltaSeconds = 0.0f;
    float spaceBackgroundTemperatureKelvin = 2.7255f;
    float thermalMixedLayerReferenceDepthMeters = 2000.0f;

    // xyz = ECEF sunDirectionUnit (for <= 300 s instantaneous mode), w = mid-interval solarConstant [W/m^2].
    glm::vec4 sunDirectionAndSolarConstant{1.0f, 0.0f, 0.0f, 0.0f};
    // 4-point Gauss-Legendre declinations [rad] and weights (for 300 s < dt < 1 yr daily-seasonal mode).
    glm::vec4 seasonalDeclinationsRadians{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 seasonalWeights{0.25f, 0.25f, 0.25f, 0.25f};
    // x = insolationMode (0=instantaneous, 1=4-pt daily seasonal, 2=12-pt full-year),
    // y = anchorLatitudeSine (for SurfaceRadiativeJump), z = axialObliquityRadians, w = reserved.
    glm::vec4 solarJumpModeAndAnchor{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = landed anchor unit normal (for SurfaceRadiativeJump instantaneous mode), w = reserved.
    glm::vec4 surfaceAnchorDirection{0.0f, 1.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation
