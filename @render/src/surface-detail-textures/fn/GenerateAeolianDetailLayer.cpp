#include "surface-detail-textures/fn/GenerateAeolianDetailLayer.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {
namespace {

// Infinitely smooth skewed wind-drift wave: broad convex windward ramp rolling over a graceful curved leeward
// slip-crest.
[[nodiscard]] float evaluateSmoothWindDriftWave(float angleRadians, float skewness, float& crestSheenOut,
                                                float& leewardHollowOut) noexcept {
    const float skewedAngle = angleRadians + skewness * std::sin(angleRadians);
    const float smoothHeight = 0.5f + 0.5f * std::sin(skewedAngle);
    crestSheenOut = smoothstepRange(0.74f, 0.99f, smoothHeight);
    leewardHollowOut = 1.0f - smoothstepRange(0.02f, 0.30f, smoothHeight);
    return smoothHeight;
}

} // namespace

SurfaceDetailHeightField generateSnowSastrugiSandRipplesDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(6.8f, 10.0f, 5.8f);

    // Broad anisotropic domain-warp lattices sculpt just 2-3 sweeping wind-carved sastrugi lobes across 512x512.
    const PeriodicGradientLattice2d longitudinalWarpLow = buildPeriodicGradientLattice2d(2, 2, 62119U);
    const PeriodicGradientLattice2d longitudinalWarpMedium = buildPeriodicGradientLattice2d(4, 2, 62627U);
    const PeriodicGradientLattice2d transverseWarpLow = buildPeriodicGradientLattice2d(2, 3, 63127U);
    const PeriodicGradientLattice2d transverseWarpMedium = buildPeriodicGradientLattice2d(4, 6, 63649U);

    // Sweeping curved sastrugi drift envelopes and gentle aerodynamic snow contours.
    const PeriodicGradientLattice2d sastrugiLobeLow = buildPeriodicGradientLattice2d(2, 3, 64151U);
    const PeriodicGradientLattice2d sastrugiLobeMedium = buildPeriodicGradientLattice2d(3, 5, 64663U);
    const PeriodicGradientLattice2d windContourUndulation = buildPeriodicGradientLattice2d(5, 3, 65167U);
    const PeriodicGradientLattice2d fineWindGrain = buildPeriodicGradientLattice2d(48, 24, 66173U);
    const PeriodicGradientLattice2d crystalMicroSparkle = buildPeriodicGradientLattice2d(96, 96, 67181U);
    const PeriodicGradientLattice2d sparkleFine = buildPeriodicGradientLattice2d(128, 128, 67699U);

    constexpr float fullTurnRadians = 2.0f * std::numbers::pi_v<float>;

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float windWarpX =
            samplePeriodicGradientNoise2d(longitudinalWarpLow, normalizedX, normalizedY) * 0.16f +
            samplePeriodicGradientNoise2d(longitudinalWarpMedium, normalizedX, normalizedY) * 0.060f;
        const float windWarpY = samplePeriodicGradientNoise2d(transverseWarpLow, normalizedX, normalizedY) * 0.15f +
                                samplePeriodicGradientNoise2d(transverseWarpMedium, normalizedX, normalizedY) * 0.055f;
        const float warpedX = normalizedX + windWarpX;
        const float warpedY = normalizedY + windWarpY;

        // Broad curved snowdrift lobes carved smoothly by prevailing wind (zero repetitive high-frequency stripes).
        const float lobePrimary = samplePeriodicGradientNoise2d(sastrugiLobeLow, warpedX, warpedY);
        const float lobeSecondary = samplePeriodicGradientNoise2d(sastrugiLobeMedium, warpedX + 0.31f, warpedY + 0.19f);
        const float sastrugiLobeBody = 0.5f + 0.5f * (lobePrimary * 0.64f + lobeSecondary * 0.36f);
        const float sastrugiEnvelope = 0.28f + 0.72f * smoothstepRange(0.16f, 0.84f, sastrugiLobeBody);

        float primaryCrestSheen = 0.0f;
        float primaryLeewardHollow = 0.0f;
        // Exact integer frequencies (2, 1) yield sweeping oblique wind-carved sastrugi with zero periodic seam error.
        const float broadDriftAngle =
            fullTurnRadians * (normalizedX * 2.0f + normalizedY * 1.0f + windWarpX * 1.50f + windWarpY * 0.60f);
        const float sweepingDriftWave =
            evaluateSmoothWindDriftWave(broadDriftAngle, 0.52f, primaryCrestSheen, primaryLeewardHollow);

        const float crossContour =
            0.5f + 0.5f * samplePeriodicGradientNoise2d(windContourUndulation, warpedX + 0.47f, warpedY + 0.63f);

        // Delicate wind-packed granular snow texture and subtle sparse crystalline micro-sparkle.
        const float windGrain =
            samplePeriodicGradientNoise2d(fineWindGrain, normalizedX + windWarpX * 0.25f, normalizedY);
        const float crystalBase = samplePeriodicGradientNoise2d(crystalMicroSparkle, normalizedX, normalizedY);
        const float crystalSharp = samplePeriodicGradientNoise2d(sparkleFine, normalizedX, normalizedY);
        const float crystalSparkle = smoothstepRange(0.54f, 0.90f, crystalBase * 0.50f + crystalSharp * 0.50f);

        const float heightSample = sweepingDriftWave * 0.56f * sastrugiEnvelope + sastrugiLobeBody * 0.28f +
                                   crossContour * 0.14f + windGrain * 0.018f + crystalBase * 0.010f;

        const float albedoSample = 0.50f + (sweepingDriftWave - 0.5f) * 0.10f +
                                   primaryCrestSheen * 0.06f * sastrugiEnvelope + crystalSparkle * 0.045f -
                                   primaryLeewardHollow * 0.06f * sastrugiEnvelope;
        const float roughnessSample = 0.48f - primaryCrestSheen * 0.09f * sastrugiEnvelope +
                                      primaryLeewardHollow * 0.09f * sastrugiEnvelope + std::abs(windGrain) * 0.07f -
                                      crystalSparkle * 0.09f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.34f, 0.66f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.26f, 0.72f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(primaryCrestSheen * 0.38f * sastrugiEnvelope + crystalSparkle * 0.34f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - primaryLeewardHollow * 0.10f * sastrugiEnvelope, 0.88f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
