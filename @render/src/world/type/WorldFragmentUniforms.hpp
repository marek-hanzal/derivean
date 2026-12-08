#pragma once

#include "surface/color/type/SurfaceGrainUniforms.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) WorldFragmentUniforms {
    glm::vec4 viewFlags{0.0f, 0.0f, 0.0f, 0.0f};            // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters, w = atmosphericLightingWeight [0..1]
    glm::vec4 shadingDirection{0.4f, 0.85f, 0.35f, 0.0f};   // xyz = normalized sun direction (ENU in surface mode, ECEF in orbital mode), w = sunElevationSine
    glm::vec4 horizonClipCenterAndPlanetRadius{0.0f};         // xy = translated D3 footprint center, z = planet radius [m]
    SurfaceGrainUniforms surfaceGrain{};
    glm::vec4 cameraPositionAndExposure{0.0f}; // xyz = active camera position (m), w = frame AgX exposure
    glm::vec4 sunDirectRadiance{2.6f, 2.5f, 2.3f, 0.0f};     // rgb = Beer-Lambert direct solar irradiance, w = surfaceAtmosphericOpticalDepthScale (P / 101,325 Pa)
    glm::vec4 skyAmbientRadiance{0.24f, 0.44f, 0.78f, 0.0f}; // rgb = zenith hemisphere sky fill, w = cameraSubmergenceDepthMeters (#127)
    glm::vec4 skySideRadiance{0.76f, 0.80f, 0.86f, 83.0f};   // rgb = sunward horizon sky fill, w = submergedFluidMaterialIndex (#127)
    glm::vec4 skyAntiRadiance{0.26f, 0.46f, 0.82f, 293.15f}; // rgb = anti-solar horizon sky fill, w = submergedFluidTemperatureKelvin (#127)
    glm::vec4 groundBounceRadiance{0.18f, 0.16f, 0.13f, 1.0f}; // rgb = sunlit ground bounce, w = authoritative solarIrradianceScale (#126)
    glm::vec4 orbitalDisplayFlags{0.0f, 1.0f, 0.0f, 0.0f}; // x = orbitalUnlitEnabled [0/1], y = display pixel scale, z = orbital display radius
    glm::vec4 orbitalFlatParams{0.0f, 0.0f, 0.0f, 1.0f};     // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = flatZoom
    glm::vec4 orbitalPlayerFlatPose{0.0f}; // xy = longitude and latitude, zw = heading in chart coordinates
    glm::vec4 orbitalDiagnosticParameters{0.0f, 0.0f, 0.0f, 0.0f}; // x = orbitalDiagnosticOverlayMode [0..9], y = inverseLogCrustAgeScale
};
static_assert(sizeof(WorldFragmentUniforms) == 288U);

} // namespace derivean::render::world
