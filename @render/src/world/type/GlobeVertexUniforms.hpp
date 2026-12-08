#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) GlobeVertexUniforms {
    glm::mat4 viewProjectionMatrix{1.0f};
    glm::vec4 globeParameters{10.0f, 2000.0f, 0.000032f, 0.0f};
    glm::vec4 surfaceAnchorEastAndMode{1.0f, 0.0f, 0.0f, 0.0f};    // xyz = anchor east ECEF, w = isSurfaceHorizonMode [0/1]
    glm::vec4 surfaceAnchorUpAndRadius{0.0f, 1.0f, 0.0f, 6371000.0f}; // xyz = anchor up ECEF, w = planetRadiusMeters
    glm::vec4 surfaceAnchorNorthAndBias{0.0f, 0.0f, 1.0f, -2.0f};  // xyz = anchor north ECEF, w = horizonRadialBiasMeters
    glm::vec4 flatMapParams{0.0f, 0.0f, 0.0f, 0.0f};               // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = stripLonOffsetRad
    glm::vec4 flatMapScale{1.0f, 1.0f, 1.0f, 0.0f};                // xy = map scale, z = orbital subdivision multiplier, w = horizon parent blend
    glm::vec4 diagnosticOverlayParameters{0.0f, 2250.0f, 1850.0f, 1.0f}; // x = overlayModeIndex, y = initialMantleTemperatureKelvin, z = upperMantleReferenceTemperatureKelvin, w = crustAgeScaleYears
    glm::vec4 diagnosticOverlayScaleLimits{35000.0f, 150000.0f, 2680.0f, 3300.0f}; // x = maxChemicalCrustMeters, y = maxLithosphereMeters, z = felsicDensity, w = mantleDensity
};
static_assert(sizeof(GlobeVertexUniforms) == 192U);

} // namespace derivean::render::world
