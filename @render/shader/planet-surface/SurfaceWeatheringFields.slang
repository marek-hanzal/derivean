// Deterministic planet-fixed procedural weathering field primitives shared across Band A (SparseSdfTerrain) and
// Band B/C (GpuTerrainMeshlet): screen-space Weingarten curvature (Rusinkiewicz 2004), ledge-anchored radial-up-aligned
// vertical desert varnish / mineral runoff streaks (Potter & Rossman 1977), and discrete stochastic microfacet
// normal perturbation glints (Jakob et al. 2014). Zero bitmap textures, zero biome branches (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceMicrostructureFields.slang"

// Estimates bounded, depth-discontinuity-safe signed local mean curvature from uniform screen-space position and
// normal derivatives (Rusinkiewicz 2004): positive on convex ridges/fracture rims, negative in concave crevices.
float evaluateScreenSpaceSurfaceCurvature(
    float3 worldPositionDerivativeX, float3 worldPositionDerivativeY, float3 worldNormalDerivativeX,
    float3 worldNormalDerivativeY, float3 surfaceNormalUnit, float3 viewDirectionUnit, float eyeDistanceMeters
) {
    const float pixelScaleMeters = max(eyeDistanceMeters * 0.0018, 0.04);
    const float minimumStepSquared = pixelScaleMeters * pixelScaleMeters * 0.16;
    const float stepSquaredX = dot(worldPositionDerivativeX, worldPositionDerivativeX);
    const float stepSquaredY = dot(worldPositionDerivativeY, worldPositionDerivativeY);
    const float stepLengthX = sqrt(max(stepSquaredX, 1.0e-8));
    const float stepLengthY = sqrt(max(stepSquaredY, 1.0e-8));

    const float curvatureAlongX =
        dot(worldNormalDerivativeX, worldPositionDerivativeX) / max(stepSquaredX, minimumStepSquared);
    const float curvatureAlongY =
        dot(worldNormalDerivativeY, worldPositionDerivativeY) / max(stepSquaredY, minimumStepSquared);

    // Reject silhouette depth-jump quads and grazing edges to guarantee zero bright silhouette halos or fireflies.
    const float maximumCoherentStepMeters = max(eyeDistanceMeters * 0.028, 0.85);
    const float coherenceWeightX =
        1.0 - smoothstep(0.50 * maximumCoherentStepMeters, maximumCoherentStepMeters, stepLengthX);
    const float coherenceWeightY =
        1.0 - smoothstep(0.50 * maximumCoherentStepMeters, maximumCoherentStepMeters, stepLengthY);
    const float weightSum = coherenceWeightX + coherenceWeightY;
    const float meanCurvaturePerMeter =
        weightSum > 1.0e-4 ? ((curvatureAlongX * coherenceWeightX + curvatureAlongY * coherenceWeightY) / weightSum)
                           : 0.0;

    const float weatheringLengthScaleMeters = clamp(0.90 + 5.2 * max(stepLengthX, stepLengthY), 0.9, 26.0);
    const float grazingAttenuation = smoothstep(0.10, 0.30, saturate(dot(surfaceNormalUnit, viewDirectionUnit)));
    const float distanceAttenuation = 1.0 - smoothstep(4500.0, 14000.0, eyeDistanceMeters);
    return clamp(meanCurvaturePerMeter * weatheringLengthScaleMeters, -1.6, 1.6) * grazingAttenuation *
           distanceAttenuation;
}

// Evaluates a non-periodic ledge-anchored downward cascade envelope below protruding stratigraphic horizons so
// vertical runoff streaks initiate cleanly beneath resistant ledges and taper naturally down vertical cliff faces.
float evaluateLedgeAnchoredCascadeEnvelope(float warpedStratigraphicHeightMeters, float ledgeSpacingMeters,
                                           float horizontalStreakVariance, float verticalFootprintMeters,
                                           uint layerSalt) {
    const float nyquistWeight = evaluateNyquistAttenuationWeight(ledgeSpacingMeters, verticalFootprintMeters);
    if (nyquistWeight <= 1.0e-3) {
        return 0.0;
    }
    const float scaledHeight = warpedStratigraphicHeightMeters / ledgeSpacingMeters;
    const float ledgeCellFloor = floor(scaledHeight);
    const float localUpwardFraction = scaledHeight - ledgeCellFloor;
    const uint ledgeCellHash = asuint(int(ledgeCellFloor) + 0x20000000);
    const float ledgeStrength = 0.40 + 0.60 * surfaceGrainHash(uint3(ledgeCellHash, layerSalt, 419u));
    const float dropBelowLedgeLip = 1.0 - localUpwardFraction;
    const float tailLengthScale = lerp(0.85, 1.65, saturate(horizontalStreakVariance));
    const float topLipOnset = smoothstep(0.0, 0.08, dropBelowLedgeLip);
    const float downwardTaper = 1.0 - smoothstep(0.24, 0.96, dropBelowLedgeLip * tailLengthScale);
    return topLipOnset * downwardTaper * ledgeStrength * nyquistWeight;
}

// Disabled vertical varnish streak primitive (returns 0.0 to eliminate dark ink filaments and abs(noise) loops).
float evaluateVerticalMineralRunoffStreaks(
    float3 materialCoordinatesMeters, float stratigraphicHeightMeters, uint4 surfaceGrid, float upwardCosine,
    float horizontalFootprintMeters, float verticalFootprintMeters
) {
    return 0.0;
}

// Physically-based discrete stochastic microfacet normal perturbation glint (Jakob et al. 2014) gated strictly on
// cold snow and glossy wet rock (wetness > 0.35), distance-attenuated over 0..60 m and strictly HDR-clamped.
float evaluatePhysicalSurfaceMicroGlint(
    float3 materialCoordinatesMeters, uint4 surfaceGrid, float3 shadingNormalUnit, float3 eastTangentUnit,
    float3 radialUpUnit, float3 southTangentUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, float isotropicFootprintMeters, float snowIceCover, float effectiveFilmWetness,
    float organicVelvetFraction, float surfaceTemperatureKelvin, float moltenPlateWeight
) {
    const float coldSnowEligibility =
        smoothstep(0.14, 0.52, snowIceCover) * (1.0 - smoothstep(271.5, 276.5, surfaceTemperatureKelvin));
    const float glossyWetRockEligibility =
        smoothstep(0.35, 0.72, effectiveFilmWetness) * (1.0 - snowIceCover) * (1.0 - organicVelvetFraction);
    const float glintEligibility = max(coldSnowEligibility, glossyWetRockEligibility * 0.80) * (1.0 - moltenPlateWeight);
    const float distanceAttenuation = 1.0 - smoothstep(16.0, 60.0, eyeDistanceMeters);
    const float nyquistAttenuation = evaluateNyquistAttenuationWeight(0.28, isotropicFootprintMeters);
    const float combinedGate = glintEligibility * distanceAttenuation * nyquistAttenuation;
    if (combinedGate <= 1.0e-4) {
        return 0.0;
    }

    const float normalDotSun = dot(shadingNormalUnit, sunDirectionUnit);
    if (normalDotSun <= 0.02) {
        return 0.0;
    }
    const float3 halfVector = viewDirectionUnit + sunDirectionUnit;
    const float halfLengthSquared = dot(halfVector, halfVector);
    if (halfLengthSquared <= 1.0e-8) {
        return 0.0;
    }
    const float3 halfVectorUnit = halfVector * rsqrt(halfLengthSquared);
    const float macroHalfAlignment = dot(shadingNormalUnit, halfVectorUnit);
    if (macroHalfAlignment <= 0.52) {
        return 0.0;
    }

    // Rebase-invariant discrete 3D crystal/wet-grain lattice with tight jittered sub-cell pinpoint kernel (never lights
    // up flat square 9 cm grid tiles on glossy shorelines or shallow submerged beds).
    const float3 viewChartShift = float3(
        dot(viewDirectionUnit, eastTangentUnit), dot(viewDirectionUnit, radialUpUnit),
        dot(viewDirectionUnit, southTangentUnit));
    const float3 facetLatticePosition = materialCoordinatesMeters * 14.0 + viewChartShift * 0.28;
    const float3 facetCellFloor = floor(facetLatticePosition);
    const float3 facetLocalCoordinates = facetLatticePosition - facetCellFloor;
    const uint3 facetCell =
        asuint(int3(facetCellFloor)) + uint3(surfaceGrid.x * 3u, 0x20000000u, surfaceGrid.y * 3u);
    const uint facetBits = surfaceGrainHashBits(facetCell);
    const float facetOccurrence = float(facetBits & 0x3FFu) * (1.0 / 1023.0);
    const float sparseGate = smoothstep(0.76, 0.985, facetOccurrence);
    if (sparseGate <= 1.0e-4) {
        return 0.0;
    }

    const uint positionHashBits = surfaceGrainHashBits(facetCell ^ uint3(0x51A7u, 0x9C3Du, 0x3E7Bu));
    const float3 jitteredSparkleCenter =
        float3(0.22, 0.22, 0.22) +
        float3(float(positionHashBits & 0x3FFu), float((positionHashBits >> 10u) & 0x3FFu),
               float((positionHashBits >> 20u) & 0x3FFu)) *
            (0.56 / 1023.0);
    const float3 deltaFromSparkleCenter = facetLocalCoordinates - jitteredSparkleCenter;
    const float3 projectedOffset =
        deltaFromSparkleCenter - shadingNormalUnit * dot(deltaFromSparkleCenter, shadingNormalUnit);
    const float sparklePinpointWeight = 1.0 - smoothstep(0.05, 0.20, length(projectedOffset));
    if (sparklePinpointWeight <= 1.0e-4) {
        return 0.0;
    }

    const float2 rawSlopeOffset =
        float2(float((facetBits >> 10u) & 0x3FFu), float((facetBits >> 20u) & 0x3FFu)) * (2.0 / 1023.0) - 1.0;
    const float spreadRadians = lerp(0.24, 0.42, coldSnowEligibility);
    const float3 tangentAxisFirst = normalize(
        abs(dot(shadingNormalUnit, radialUpUnit)) < 0.92
            ? cross(radialUpUnit, shadingNormalUnit)
            : cross(eastTangentUnit, shadingNormalUnit));
    const float3 tangentAxisSecond = cross(shadingNormalUnit, tangentAxisFirst);
    const float3 microfacetNormalUnit = normalize(
        shadingNormalUnit + (tangentAxisFirst * rawSlopeOffset.x + tangentAxisSecond * rawSlopeOffset.y) * spreadRadians);

    const float facetDotHalf = saturate(dot(microfacetNormalUnit, halfVectorUnit));
    const float sharpGlintLobe = smoothstep(0.955, 0.998, facetDotHalf);
    const float rakingSunlightWeight = lerp(1.0, 0.58, smoothstep(0.14, 0.72, normalDotSun));
    return clamp(sharpGlintLobe * sharpGlintLobe * sparseGate * sparklePinpointWeight * combinedGate *
                     rakingSunlightWeight * 1.45,
                 0.0, 1.0);
}
