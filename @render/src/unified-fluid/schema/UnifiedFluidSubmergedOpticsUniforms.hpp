#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::unifiedFluid {

// Matches Slang UnifiedFluidSubmergedOpticsUniforms (96 bytes = 6 x 16B std140).
// Drives #730 Analytic Refractive Water Caustics (Jacobian + Chromatic Dispersion) & Underwater Volumetric God-Rays.
struct alignas(16) UnifiedFluidSubmergedOpticsUniforms {
    // xy: viewport origin [px], zw: inverse backing texture dimensions (1 / width, 1 / height).
    glm::vec4 viewportOriginAndInverseTargetSize{0.0f, 0.0f, 0.0f, 0.0f};
    // x: nearPlaneMeters, y: farPlaneMeters, z: useLinearHdrOutput (> 0.5), w: enableCaustics (> 0.5).
    glm::vec4 projectionNearFarAndFlags{0.1f, 100000.0f, 0.0f, 1.0f};
    // x: fluidRefractiveIndex (1.333), y: chromaticDispersionHalfSpread (0.0037),
    // z: causticIntensityScale (1.0), w: solarAngularDiameterRadians (0.0093).
    glm::vec4 causticOpticsParameters{1.333f, 0.0037f, 1.0f, 0.0093f};
    // x: localFluidSurfaceElevationMeters, y: cameraSubmersionDepthMeters,
    // z: underwaterTurbidityFraction [0..1], w: underwaterHenyeyGreensteinAsymmetry (0.72).
    glm::vec4 underwaterMediumParameters{0.0f, 0.0f, 0.0f, 0.72f};
    // xyz: underwater optical absorption coefficient per meter [1/m],
    // w: underwater particulate volume backscatter coefficient per meter [1/m].
    glm::vec4 underwaterAbsorptionAndBackscatter{0.340f, 0.0434f, 0.00635f, 0.002f};
    // x: targetWidthPixels, y: targetHeightPixels, z: viewportWidthPixels, w: viewportHeightPixels.
    glm::uvec4 targetAndViewportDimensions{0U, 0U, 0U, 0U};
};

static_assert(sizeof(UnifiedFluidSubmergedOpticsUniforms) == 96U &&
              alignof(UnifiedFluidSubmergedOpticsUniforms) == 16U);

} // namespace derivean::render::unifiedFluid
