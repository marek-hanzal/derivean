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

// Planet-fixed, radial-up-aligned vertical desert varnish / mineral runoff streak field (Potter & Rossman 1977)
// evaluated in rebase-invariant 3D anisotropic cliff coordinates with strict ddx/ddy Nyquist band-limiting.
float evaluateVerticalMineralRunoffStreaks(
    float3 materialCoordinatesMeters, float stratigraphicHeightMeters, uint4 surfaceGrid, float upwardCosine,
    float horizontalFootprintMeters, float verticalFootprintMeters
) {
    const float cliffSlopeMask = 1.0 - smoothstep(0.26, 0.75, upwardCosine);
    if (cliffSlopeMask <= 1.0e-3) {
        return 0.0;
    }

    const float macroBandWeight = evaluateNyquistAttenuationWeight(24.0, horizontalFootprintMeters);
    const float mesoBandWeight = evaluateNyquistAttenuationWeight(7.2, horizontalFootprintMeters);
    const float fineBandWeight = evaluateNyquistAttenuationWeight(2.2, horizontalFootprintMeters);
    if (macroBandWeight <= 1.0e-3 && mesoBandWeight <= 1.0e-3 && fineBandWeight <= 1.0e-3) {
        return 0.0;
    }

    const float cellsPerMeter = float(max(surfaceGrid.z, 1u));
    const float2 horizontalVoxelCoordinates = materialCoordinatesMeters.xz * cellsPerMeter;
    const float2 horizontalVoxelFloor = floor(horizontalVoxelCoordinates);
    const float2 horizontalVoxelFraction = horizontalVoxelCoordinates - horizontalVoxelFloor;
    const uint2 biasedHorizontalCell =
        asuint(int2(horizontalVoxelFloor)) + surfaceGrid.xy + uint2(0x40000000u, 0x40000000u);

    // Vertically compressed radial-elevation coordinates stretch streaks strictly along radialUpUnit at all azimuths.
    const float compressedVerticalVoxel = materialCoordinatesMeters.y * (0.14 * cellsPerMeter);
    const float verticalFloor = floor(compressedVerticalVoxel);
    const float verticalFraction = compressedVerticalVoxel - verticalFloor;
    const uint biasedVerticalCell = asuint(int(verticalFloor)) + 0x40000000u;
    const uint3 stretchedCell = uint3(biasedHorizontalCell.x, biasedVerticalCell, biasedHorizontalCell.y);
    const float3 stretchedFraction = float3(horizontalVoxelFraction.x, verticalFraction, horizontalVoxelFraction.y);

    float macroStreakNoise = 0.0;
    float mesoStreakNoise = 0.0;
    float fineStreakNoise = 0.0;
    if (macroBandWeight > 1.0e-3) {
        macroStreakNoise = evaluateRebaseInvariantScalarOctaveThreeDimensional(
            stretchedCell, stretchedFraction, 1u, 6u, uint3(823u, 149u, 1997u));
    }
    if (mesoBandWeight > 1.0e-3) {
        mesoStreakNoise = evaluateRebaseInvariantScalarOctaveThreeDimensional(
            stretchedCell, stretchedFraction, 3u, 6u, uint3(1367u, 509u, 2741u));
    }
    if (fineBandWeight > 1.0e-3) {
        fineStreakNoise = evaluateRebaseInvariantScalarOctaveThreeDimensional(
            stretchedCell, stretchedFraction, 5u, 5u, uint3(2131u, 911u, 3517u));
    }

    const float combinedColumnSignal =
        macroStreakNoise * (0.58 * macroBandWeight) + mesoStreakNoise * (0.46 * mesoBandWeight) +
        fineStreakNoise * (0.28 * fineBandWeight);
    const float columnRibbonMask = smoothstep(0.03, 0.42, combinedColumnSignal);
    // Pinched vertical seepage filaments accentuate dark manganese/iron-oxide desert varnish tapestries on steep walls.
    const float rawMesoFilament = saturate(1.0 - abs(mesoStreakNoise) * 2.8);
    const float mesoFilament =
        (rawMesoFilament * rawMesoFilament) * mesoBandWeight * smoothstep(-0.18, 0.25, macroStreakNoise * macroBandWeight);
    const float fineDripMask =
        smoothstep(0.10, 0.46, mesoStreakNoise * mesoBandWeight * 0.72 + fineStreakNoise * fineBandWeight * 0.54);

    const float warpedStratigraphicHeightMeters = stratigraphicHeightMeters + 2.8 * macroStreakNoise * macroBandWeight;
    const float macroLedgeCascade = evaluateLedgeAnchoredCascadeEnvelope(
        warpedStratigraphicHeightMeters, 28.0, 0.5 + 0.5 * mesoStreakNoise, verticalFootprintMeters, 613u);
    const float mesoLedgeCascade = evaluateLedgeAnchoredCascadeEnvelope(
        warpedStratigraphicHeightMeters, 11.0, 0.5 + 0.5 * fineStreakNoise, verticalFootprintMeters, 1297u);
    const float ledgeAnchorMask = saturate(max(macroLedgeCascade, mesoLedgeCascade * 0.88));

    const float combinedStreaks = saturate(
        columnRibbonMask * (0.48 + 0.52 * ledgeAnchorMask) +
        (mesoFilament * 0.58 + fineDripMask * 0.34) * (0.36 + 0.64 * ledgeAnchorMask));
    return combinedStreaks * cliffSlopeMask;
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

    // Rebase-invariant discrete 3D crystal/wet-grain lattice perturbed slightly by view direction for live twinkle.
    const float3 viewChartShift = float3(
        dot(viewDirectionUnit, eastTangentUnit), dot(viewDirectionUnit, radialUpUnit),
        dot(viewDirectionUnit, southTangentUnit));
    const float3 facetLatticePosition = materialCoordinatesMeters * 11.0 + viewChartShift * 0.36;
    const uint3 facetCell =
        asuint(int3(floor(facetLatticePosition))) + uint3(surfaceGrid.x * 3u, 0x20000000u, surfaceGrid.y * 3u);
    const uint facetBits = surfaceGrainHashBits(facetCell);
    const float facetOccurrence = float(facetBits & 0x3FFu) * (1.0 / 1023.0);
    const float sparseGate = smoothstep(0.74, 0.985, facetOccurrence);
    if (sparseGate <= 1.0e-4) {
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
    return clamp(sharpGlintLobe * sharpGlintLobe * sparseGate * combinedGate * rakingSunlightWeight * 1.45, 0.0, 1.0);
}
