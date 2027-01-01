// Shared scale-invariant SurfaceAnchorSlot GPU schema (64-byte std140), world-locked Natural Rest field,
// C^1 smooth overlap weight, clast safe-zone gating, and micro-scale (0.1..2 m) fissure/vein anchor hook (#662).
// Reference: Paris, Galin, Peytavie, Guerin, & Gain (2019), ACM TOG 38(6), DOI 10.1145/3342765 (docs/credits.md).
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

static const uint surfaceAnchorAvailabilityMineralFissureVein = 1u << 0u;
static const uint surfaceAnchorAvailabilitySurfaceClastScatter = 1u << 1u;
static const uint surfaceAnchorAvailabilityTalusApronDeposit = 1u << 2u;
static const uint surfaceAnchorAvailabilityOverhangUndercutAlcove = 1u << 3u;
static const uint surfaceAnchorAvailabilityNaturalSpanArch = 1u << 4u;
static const uint surfaceAnchorAvailabilityDissolutionCavityEntrance = 1u << 5u;
static const uint surfaceAnchorAvailabilityCascadeDropLip = 1u << 6u;
static const uint surfaceAnchorAvailabilityOutcropBenchLedge = 1u << 7u;

static const uint surfaceAnchorScaleBandMicro = 0u;
static const uint surfaceAnchorScaleBandMedium = 1u;
static const uint surfaceAnchorScaleBandMacro = 2u;

// Matches C++ GpuSurfaceAnchorSlot (64 bytes, 4 x 16B std140) byte-for-byte.
struct GpuSurfaceAnchorSlot {
    float4 centerMetersAndCoreRadius;
    float4 normalUnitAndInfluenceRadius;
    float4 tangentUnitAndAmplitude;
    float naturalRestWeight;
    float slopeTangent;
    float bedrockHardness;
    uint packedAvailabilityMaskAndScaleBand;
};

// Smooth C^1 cubic radial overlap weight: 1.0 inside coreRadiusMeters, smoothly falling to 0.0 at influenceRadiusMeters.
float evaluateSurfaceAnchorSmoothOverlapWeight(float distanceMeters, float coreRadiusMeters,
                                               float influenceRadiusMeters) {
    const float safeCoreRadius = max(coreRadiusMeters, 1.0e-3);
    const float safeInfluenceRadius = max(influenceRadiusMeters, safeCoreRadius + 1.0e-3);
    return 1.0 - smoothstep(safeCoreRadius, safeInfluenceRadius, distanceMeters);
}

// World-locked low-frequency natural visual rest field in [0..1] (identical 42 m + 19 m wavelengths to CPU Pillar 1).
float evaluateSurfaceAnchorNaturalRestWeight(SparseSdfGridUniforms grid, float3 chartPointMeters) {
    const float broadRestWave =
        evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 420, 0x52455354u);
    const float mediumRestWave =
        evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 190, 0x52455332u);
    const float combinedField = 0.5 + 0.85 * (0.72 * broadRestWave + 0.28 * mediumRestWave);
    return smoothstep(0.26, 0.80, combinedField);
}

// Safe-zone evaluation for medium-scale (2..50 m) surface clast / stone / foliage clutter: strictly suppresses sharp
// convex escarpment rims, vertical sheer walls, overhang ceilings, and calm natural rest pockets while favoring
// stable footslope aprons, benches, and concave collection pockets.
float evaluateSurfaceAnchorClastSafeZoneWeight(float3 surfaceNormalChartUnit, float localConvexityMeters,
                                               float maximumNeighborSlope, float undercutRecessWeight,
                                               float naturalRestWeight, out float footslopePocketBoostOut) {
    const float upwardCosine = surfaceNormalChartUnit.y;
    const float sheerWallAndCeilingGate = smoothstep(0.42, 0.72, upwardCosine);
    const float steepNeighborMask = smoothstep(0.58, 1.05, maximumNeighborSlope);
    const float convexRimSuppression = 1.0 - smoothstep(0.18, 0.55, localConvexityMeters) * steepNeighborMask;
    const float overhangInteriorSuppression = 1.0 - smoothstep(0.12, 0.45, undercutRecessWeight);
    const float calmRestSuppression = lerp(1.0, 0.10, smoothstep(0.54, 0.84, naturalRestWeight));

    const float concavePocketMask = smoothstep(0.06, 0.45, -localConvexityMeters);
    const float moderateFootslopeMask =
        smoothstep(0.55, 0.88, upwardCosine) * (1.0 - smoothstep(0.95, 1.0, upwardCosine));
    footslopePocketBoostOut = saturate(concavePocketMask * 0.70 + moderateFootslopeMask * 0.40);
    return saturate(sheerWallAndCeilingGate * convexRimSuppression * overhangInteriorSuppression * calmRestSuppression);
}

// Micro-scale (0.1..2 m) deterministic bedrock fissure & mineralization vein anchor weight (Phase 4 #662 hook).
// Returns normalized [0..1] anchor strength along exposed competent bedrock micro-joints and fractures.
float evaluateMicroFissureVeinAnchorWeight(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                           float3 surfaceNormalChartUnit, float bedrockHardness,
                                           float fractureProximity, float naturalRestWeight) {
    const float competenceGate = smoothstep(0.30, 0.78, saturate(bedrockHardness));
    const float restGate = 1.0 - smoothstep(0.62, 0.90, saturate(naturalRestWeight));
    if (competenceGate * restGate <= 1.0e-3) {
        return 0.0;
    }

    // Dual-scale micro joint network at 0.5 m and 1.4 m (strictly inside 0.1..2.0 m Micro scale band).
    const float3 stretchedPrimary = float3(chartPointMeters.x, chartPointMeters.y * 0.65, chartPointMeters.z);
    const float fineFissureSignal =
        evaluateExactWorldLockedNoiseSignedFixedTenths(grid, stretchedPrimary, 5, 0x46495331u);
    const float coarseFissureSignal =
        evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 14, 0x46495332u);
    const float warpedSignal = fineFissureSignal + 0.42 * coarseFissureSignal;
    const float crackRidgeMask = 1.0 - smoothstep(0.0, 0.17, abs(warpedSignal));
    const float secondaryCrackMask = 1.0 - smoothstep(0.0, 0.14, abs(coarseFissureSignal - 0.18 * fineFissureSignal));

    // Exposed cliff faces and fractured bedrock joints focus mineral vein precipitation and capillary moisture.
    const float exposureBias = lerp(0.55, 1.0, 1.0 - smoothstep(0.45, 0.92, abs(surfaceNormalChartUnit.y)));
    const float fractureAmplification = lerp(0.38, 1.0, smoothstep(0.05, 0.58, saturate(fractureProximity)));
    return saturate(max(crackRidgeMask, secondaryCrackMask * 0.72) * competenceGate * restGate * exposureBias *
                    fractureAmplification);
}
