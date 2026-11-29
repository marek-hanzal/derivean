#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "sky/type/CelestialFX.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <glm/glm.hpp>

namespace derivean::render {

enum class FlashlightMode : uint8_t {
    Off = 0,
    Pocket = 1,
    Searchlight = 2,
    Flood = 3,
};

struct SkyBuildOptions {
    bool plain{};
    FlashlightMode flashlight{FlashlightMode::Off};
    float elapsedSec{};
    float viewDistance{260000.0f};
};

struct SkyLightResult {
    SkyUniforms uniforms{};
    float skyLuminance{};
    float glareStrength{};
    glm::vec3 apparentSunDir{0.0f, 1.0f, 0.0f};
    glm::vec3 directSunColor{1.0f, 0.96f, 0.88f};
    float exposure{1.0f};
};

// Converts Johnson B-V color index to normalized linear sRGB (Ballesteros 2012).
glm::vec3 bvToLinearRgb(float bv);

// Builds physically-based Rayleigh + Mie + Chappuis Ozone + cervanky sky uniforms and AgX daylight exposure.
SkyLightResult buildSkyUniforms(const derivean::Frame& frame, const CameraMatrices& cam, const SkyBuildOptions& opts);

// Applies localized transient sky light (close ground lightning stroke or V < -4.5 fireball) to terrain/water hemisphere irradiance.
void applyTransientSkyLight(SkyUniforms& uniforms, const TransientSkyLight& light);

} // namespace derivean::render
