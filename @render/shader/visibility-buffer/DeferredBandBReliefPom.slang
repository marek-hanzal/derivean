// 5-step + secant Parallax Occlusion Mapping (POM) / Relief raymarch + cavity AO + deterministic 3D triplanar rock
// micro-normal on steep Band B GPU meshlet walls (slope > 0.35, smoothly fading across 120..900 m, ZERO ddx/ddy).
// References: Policarpo, Oliveira & Comba (2005); Tatarchuk (2006) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

struct BandBReliefParallaxResult {
    float3 displacedChartPointMeters;
    float3 perturbedWorldNormalUnit;
    float cavityAmbientOcclusion;
    float directSelfShadowVisibility;
    float activeWeight;
};

float evaluateBandBStratifiedRockReliefHeight(float3 chartPointMeters, float stratigraphicHeightOffsetMeters,
                                              float3 stratigraphicGradientChart, float filterWidthMeters) {
    const float stratigraphicCoordinateMeters = chartPointMeters.y + stratigraphicHeightOffsetMeters;
    const float nyquistCoarse = 1.0 - smoothstep(0.28, 0.65, filterWidthMeters / 4.2);
    const float nyquistFine = 1.0 - smoothstep(0.24, 0.58, filterWidthMeters / 1.45);
    const float nyquistJoint = 1.0 - smoothstep(0.25, 0.60, filterWidthMeters / 3.4);

    // 1. Stratified dipping rock bedding ledges (alternating protruding caprock & recessed bedding partings).
    const uint3 zeroBaseCell = uint3(0u, 0u, 0u);
    const float coarseWarp = evaluateScalarValueNoiseThreeDimensional(zeroBaseCell, chartPointMeters * 0.085) * 1.35;
    const float coarseCycle = frac((stratigraphicCoordinateMeters + coarseWarp) * (1.0 / 4.2));
    const float coarseBed = smoothstep(0.08, 0.24, coarseCycle) * (1.0 - smoothstep(0.76, 0.94, coarseCycle));

    const float fineWarp =
        evaluateScalarValueNoiseThreeDimensional(zeroBaseCell, chartPointMeters * 0.24 + float3(7.3, 2.1, -5.9)) * 0.42;
    const float fineCycle = frac((stratigraphicCoordinateMeters + fineWarp) * (1.0 / 1.45));
    const float fineBed = smoothstep(0.12, 0.30, fineCycle) * (1.0 - smoothstep(0.72, 0.92, fineCycle));

    // 2. Vertical conjugate rock jointing fissures & angular crag facets along steep rock faces.
    const float3 horizontalCoordinate = float3(chartPointMeters.x, chartPointMeters.y * 0.18, chartPointMeters.z);
    const float jointSignalPrimary = abs(evaluateScalarValueNoiseThreeDimensional(
        zeroBaseCell, horizontalCoordinate * 0.29 + float3(13.7, 0.0, -9.1)));
    const float jointSignalSecondary = abs(evaluateScalarValueNoiseThreeDimensional(
        zeroBaseCell, horizontalCoordinate * 0.47 + float3(-19.2, 4.3, 11.4)));
    const float jointCarve = (1.0 - smoothstep(0.02, 0.14, jointSignalPrimary)) * 0.62 +
                             (1.0 - smoothstep(0.02, 0.12, jointSignalSecondary)) * 0.38;

    const float rockFacet = 0.5 + 0.5 * evaluateScalarValueNoiseThreeDimensional(
                                            zeroBaseCell, chartPointMeters * 0.38 + stratigraphicGradientChart * 0.4);
    const float baseRelief = 0.50 + 0.26 * (coarseBed - 0.5) * nyquistCoarse +
                             0.16 * (fineBed - 0.5) * nyquistFine +
                             0.14 * (rockFacet - 0.5) * nyquistFine -
                             0.34 * jointCarve * nyquistJoint;
    return saturate(baseRelief);
}

BandBReliefParallaxResult evaluateBandBSteepWallReliefParallax(
    float3 chartPointMeters, float3 worldNormalUnit, float3 radialUpUnit, float3 chartEastWorldUnit,
    float3 chartUpWorldUnit, float3 chartSouthWorldUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float isotropicFootprintMeters, float stratigraphicHeightOffsetMeters,
    float3 stratigraphicGradientChart, float bedrockAndTalusWeight
) {
    BandBReliefParallaxResult result;
    result.displacedChartPointMeters = chartPointMeters;
    result.perturbedWorldNormalUnit = worldNormalUnit;
    result.cavityAmbientOcclusion = 1.0;
    result.directSelfShadowVisibility = 1.0;
    result.activeWeight = 0.0;

    // Active on Band B steep walls (slope > 0.35), smoothly fading across 120..900 m.
    const float distanceGate =
        smoothstep(35.0, 120.0, eyeDistanceMeters) * (1.0 - smoothstep(520.0, 920.0, eyeDistanceMeters));
    const float normalUpDot = saturate(dot(worldNormalUnit, radialUpUnit));
    const float slopeTangent = sqrt(max(1.0 - normalUpDot * normalUpDot, 0.0)) / max(normalUpDot, 0.12);
    const float steepWallGate = smoothstep(0.34, 0.72, slopeTangent);
    const float reliefWeight = distanceGate * steepWallGate * saturate(bedrockAndTalusWeight);
    if (reliefWeight <= 1.0e-3) {
        return result;
    }

    // Build orthonormal wall tangent frame purely from worldNormalUnit & radialUpUnit (zero ddx/ddy).
    const float3 rawHorizontalTangent = cross(radialUpUnit, worldNormalUnit);
    const float horizontalLength = length(rawHorizontalTangent);
    const float3 tangentWorldUnit =
        horizontalLength > 1.0e-4 ? (rawHorizontalTangent / horizontalLength)
                                  : normalize(chartEastWorldUnit - worldNormalUnit * dot(chartEastWorldUnit, worldNormalUnit));
    const float3 bitangentWorldUnit = normalize(cross(worldNormalUnit, tangentWorldUnit));

    // Project wall tangent axes into the planet chart coordinate basis for exact curved-planet parallax stepping.
    const float3 tangentChartUnit = float3(
        dot(tangentWorldUnit, chartEastWorldUnit), dot(tangentWorldUnit, chartUpWorldUnit),
        dot(tangentWorldUnit, chartSouthWorldUnit));
    const float3 bitangentChartUnit = float3(
        dot(bitangentWorldUnit, chartEastWorldUnit), dot(bitangentWorldUnit, chartUpWorldUnit),
        dot(bitangentWorldUnit, chartSouthWorldUnit));

    const float viewTangentX = dot(viewDirectionUnit, tangentWorldUnit);
    const float viewTangentY = dot(viewDirectionUnit, bitangentWorldUnit);
    const float viewNormalZ = max(dot(viewDirectionUnit, worldNormalUnit), 0.28);
    const float reliefDepthMeters = clamp(0.95 + 0.0018 * eyeDistanceMeters, 0.95, 2.25) * reliefWeight;

    const float3 stepDirectionChart = -(tangentChartUnit * viewTangentX + bitangentChartUnit * viewTangentY) / viewNormalZ;
    const float stepScaleMeters = reliefDepthMeters * 0.20; // 5 linear steps

    float previousRayHeight = 1.0;
    float previousFieldHeight = evaluateBandBStratifiedRockReliefHeight(
        chartPointMeters, stratigraphicHeightOffsetMeters, stratigraphicGradientChart, isotropicFootprintMeters);
    float convergedStepFraction = 0.0;
    float convergedFieldHeight = previousFieldHeight;

    // 5-step linear search + 1-step secant intersection (Policarpo et al. 2005; Tatarchuk 2006).
    [unroll]
    for (uint stepIndex = 1u; stepIndex <= 5u; ++stepIndex) {
        const float currentRayHeight = 1.0 - float(stepIndex) * 0.20;
        const float3 probeChartPoint = chartPointMeters + stepDirectionChart * (float(stepIndex) * stepScaleMeters);
        const float currentFieldHeight = evaluateBandBStratifiedRockReliefHeight(
            probeChartPoint, stratigraphicHeightOffsetMeters, stratigraphicGradientChart, isotropicFootprintMeters);
        if (currentFieldHeight >= currentRayHeight) {
            const float afterDepth = currentFieldHeight - currentRayHeight;
            const float beforeDepth = previousRayHeight - previousFieldHeight;
            const float secantWeight = saturate(beforeDepth / max(beforeDepth + afterDepth, 1.0e-4));
            convergedStepFraction = (float(stepIndex - 1u) + secantWeight) * 0.20;
            convergedFieldHeight = lerp(previousFieldHeight, currentFieldHeight, secantWeight);
            break;
        }
        previousRayHeight = currentRayHeight;
        previousFieldHeight = currentFieldHeight;
        convergedStepFraction = float(stepIndex) * 0.20;
        convergedFieldHeight = currentFieldHeight;
    }

    const float3 displacedChartPoint = chartPointMeters + stepDirectionChart * (convergedStepFraction * reliefDepthMeters);

    // Analytical central-difference relief micro-normal using ray-differential footprint (zero ddx/ddy).
    const float gradientStepMeters = clamp(isotropicFootprintMeters * 0.90, 0.20, 2.60);
    const float heightPlusTangent = evaluateBandBStratifiedRockReliefHeight(
        displacedChartPoint + tangentChartUnit * gradientStepMeters, stratigraphicHeightOffsetMeters,
        stratigraphicGradientChart, isotropicFootprintMeters);
    const float heightMinusTangent = evaluateBandBStratifiedRockReliefHeight(
        displacedChartPoint - tangentChartUnit * gradientStepMeters, stratigraphicHeightOffsetMeters,
        stratigraphicGradientChart, isotropicFootprintMeters);
    const float heightPlusBitangent = evaluateBandBStratifiedRockReliefHeight(
        displacedChartPoint + bitangentChartUnit * gradientStepMeters, stratigraphicHeightOffsetMeters,
        stratigraphicGradientChart, isotropicFootprintMeters);
    const float heightMinusBitangent = evaluateBandBStratifiedRockReliefHeight(
        displacedChartPoint - bitangentChartUnit * gradientStepMeters, stratigraphicHeightOffsetMeters,
        stratigraphicGradientChart, isotropicFootprintMeters);

    const float normalStrength = 1.45 * reliefWeight;
    const float tangentSlope =
        (heightPlusTangent - heightMinusTangent) / max(2.0 * gradientStepMeters, 0.1) * reliefDepthMeters * normalStrength;
    const float bitangentSlope =
        (heightPlusBitangent - heightMinusBitangent) / max(2.0 * gradientStepMeters, 0.1) * reliefDepthMeters * normalStrength;
    float3 perturbedNormal =
        normalize(worldNormalUnit - tangentWorldUnit * tangentSlope - bitangentWorldUnit * bitangentSlope);
    const float perturbedDotView = dot(perturbedNormal, viewDirectionUnit);
    if (perturbedDotView < 0.04) {
        perturbedNormal = normalize(perturbedNormal + viewDirectionUnit * (0.04 - perturbedDotView));
    }

    // 1-tap directional ledge self-shadow along sun tangent projection + cavity AO from relief depth.
    float selfShadowVisibility = 1.0;
    const float sunNormalDot = dot(sunDirectionUnit, worldNormalUnit);
    if (sunNormalDot > 0.02) {
        const float sunTangentProjection = dot(sunDirectionUnit, tangentWorldUnit);
        const float sunBitangentProjection = dot(sunDirectionUnit, bitangentWorldUnit);
        const float3 sunProbeOffsetChart =
            (tangentChartUnit * sunTangentProjection + bitangentChartUnit * sunBitangentProjection) *
            (reliefDepthMeters * 0.45 / max(sunNormalDot, 0.25));
        const float sunHorizonHeight = evaluateBandBStratifiedRockReliefHeight(
            displacedChartPoint + sunProbeOffsetChart, stratigraphicHeightOffsetMeters,
            stratigraphicGradientChart, isotropicFootprintMeters);
        const float occluderRise = max(sunHorizonHeight - convergedFieldHeight - 0.10, 0.0);
        selfShadowVisibility = lerp(1.0, saturate(1.0 - occluderRise * 1.85), reliefWeight * 0.80);
    }

    result.displacedChartPointMeters = displacedChartPoint;
    result.perturbedWorldNormalUnit = perturbedNormal;
    result.cavityAmbientOcclusion = lerp(1.0, lerp(0.56, 1.04, convergedFieldHeight), reliefWeight * 0.85);
    result.directSelfShadowVisibility = selfShadowVisibility;
    result.activeWeight = reliefWeight;
    return result;
}
