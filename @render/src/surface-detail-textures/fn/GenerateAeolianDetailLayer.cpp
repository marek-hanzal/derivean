#include "surface-detail-textures/fn/GenerateAeolianDetailLayer.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {
namespace {

// Asymmetric aeolian wave: gently swept convex windward ramp up to crestFraction, then steep concave leeward slip-face.
[[nodiscard]] float evaluateAsymmetricRippleWave(float phaseCoordinate, float crestFraction, float& crestSharpnessOut,
                                                 float& slipTroughOut) noexcept {
    const float fraction = phaseCoordinate - std::floor(phaseCoordinate);
    const float distanceToCrest = std::abs(fraction - crestFraction);
    crestSharpnessOut = 1.0f - smoothstepRange(0.015f, 0.095f, distanceToCrest);
    slipTroughOut =
        smoothstepRange(crestFraction + 0.05f, 0.96f, fraction) * (1.0f - smoothstepRange(0.96f, 1.0f, fraction));

    if (fraction < crestFraction) {
        const float windwardProgress = fraction / crestFraction;
        return std::pow(std::max(windwardProgress, 0.0f), 0.78f);
    }
    const float leewardProgress = (fraction - crestFraction) / std::max(1.0f - crestFraction, 1.0e-4f);
    return std::pow(std::max(1.0f - leewardProgress, 0.0f), 1.75f);
}

} // namespace

SurfaceDetailHeightField generateSnowSastrugiSandRipplesDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.5f, 11.5f, 9.0f);

    const PeriodicGradientLattice2d crestMeander = buildPeriodicGradientLattice2d(4, 10, 62119U);
    const PeriodicGradientLattice2d crestBifurcation = buildPeriodicGradientLattice2d(6, 6, 63127U);
    const PeriodicGradientLattice2d sastrugiScour = buildPeriodicGradientLattice2d(6, 22, 64151U);
    const PeriodicGradientLattice2d secondaryWarp = buildPeriodicGradientLattice2d(10, 14, 65167U);
    const PeriodicGradientLattice2d crystalPits = buildPeriodicGradientLattice2d(64, 64, 66173U);
    const PeriodicGradientLattice2d microSparkle = buildPeriodicGradientLattice2d(128, 128, 67181U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float meander = samplePeriodicGradientNoise2d(crestMeander, normalizedX, normalizedY);
        const float bifurcation = samplePeriodicGradientNoise2d(crestBifurcation, normalizedX, normalizedY);
        const float scour = samplePeriodicGradientNoise2d(sastrugiScour, normalizedX, normalizedY);
        const float rippleWarp = samplePeriodicGradientNoise2d(secondaryWarp, normalizedX, normalizedY);

        float primaryCrest = 0.0f;
        float primaryTrough = 0.0f;
        const float primaryPhase = normalizedX * 8.0f + meander * 0.72f + bifurcation * 0.28f;
        const float primaryRipple = evaluateAsymmetricRippleWave(primaryPhase, 0.74f, primaryCrest, primaryTrough);

        float secondaryCrest = 0.0f;
        float secondaryTrough = 0.0f;
        const float secondaryPhase = normalizedX * 16.0f + meander * 1.15f + rippleWarp * 0.34f;
        const float secondaryRipple =
            evaluateAsymmetricRippleWave(secondaryPhase, 0.72f, secondaryCrest, secondaryTrough);

        // Wind-scoured sastrugi amplitude envelopes along each ridge.
        const float scourEnvelope = 0.68f + 0.32f * (0.5f + 0.5f * scour);
        const float finePits = samplePeriodicGradientNoise2d(crystalPits, normalizedX, normalizedY);
        const float crystalGrain = samplePeriodicGradientNoise2d(microSparkle, normalizedX, normalizedY);
        const float pittedMicroRelief = finePits * 0.032f + crystalGrain * 0.020f;

        const float heightSample =
            primaryRipple * 0.68f * scourEnvelope + secondaryRipple * 0.22f + scour * 0.08f + pittedMicroRelief;

        const float albedoSample = 0.50f + primaryCrest * 0.14f + secondaryCrest * 0.05f +
                                   (primaryRipple - 0.5f) * 0.14f + crystalGrain * 0.045f - primaryTrough * 0.12f;
        const float roughnessSample =
            0.46f - primaryCrest * 0.10f + primaryTrough * 0.16f + std::abs(finePits) * 0.12f + crystalGrain * 0.06f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.16f, 0.90f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.14f, 0.88f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(primaryCrest * 0.82f * scourEnvelope + secondaryCrest * 0.32f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - primaryTrough * 0.38f - secondaryTrough * 0.14f, 0.48f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
