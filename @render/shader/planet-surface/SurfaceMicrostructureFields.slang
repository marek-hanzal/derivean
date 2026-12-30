// Analytical procedural microstructure field primitives with exact spatial derivatives for triplanar geological
// relief: Nyquist wavelength band-limiting, rebase-invariant biplanar Voronoi (Worley 1996) angular rock cleavage
// facets and irregular fracture borders (zero periodic grids or contour loops), 3-tier stratigraphic bedding ledges,
// anisotropic wind-sculpted sastrugi/sand grain, and Nyquist-gated sunlit ice-crystal micro-glints.
// References: Worley (1996); Perlin (2002); Quilez (2020); Jarzynski & Olano (2020) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

struct VoronoiRockFacetSample {
    float edgeDistance;
    float2 bevelGradientPlane;
    float2 cellTiltPlane;
    float cellToneSigned;
};

float evaluateNyquistAttenuationWeight(float wavelengthMeters, float pixelFootprintMeters) {
    return 1.0 - smoothstep(0.20 * wavelengthMeters, 0.52 * wavelengthMeters, pixelFootprintMeters);
}

// Evaluates rebase-invariant 3D quintic gradient noise with spatial derivative scaled to exact 1/meter units.
float4 sampleMetricOctaveThreeDimensional(uint3 biasedVoxelCell, float3 voxelFraction, float cellsPerMeter,
                                          uint numerator, uint shiftBits, uint3 seedSalt) {
    const float4 latticeSample =
        evaluateRebaseInvariantOctaveThreeDimensional(biasedVoxelCell, voxelFraction, numerator, shiftBits, seedSalt);
    const float frequencyPerMeter = (float(numerator) / float(1u << shiftBits)) * cellsPerMeter;
    return float4(latticeSample.x, latticeSample.yzw * frequencyPerMeter);
}

// Evaluates exact Euclidean Voronoi border distance, bevel gradient, per-cell random cleavage facet tilt, and
// per-cell mineral tone on a 2D rebase-invariant plane (3x3 neighborhood = 9 cached integer hashes, single pass).
VoronoiRockFacetSample evaluateVoronoiPlaneFacets(int2 baseCell, float2 localFraction, uint planeSalt) {
    float2 neighborDeltas[9];
    float closestDistanceSquared = 1.0e6;
    int closestFlatIndex = 0;
    float2 closestDelta = float2(0.0, 0.0);
    uint3 closestCellIdentifier = uint3(0u, 0u, 0u);

    int flatIndex = 0;
    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 neighborCell = baseCell + int2(offsetX, offsetY);
            const uint3 hashKey = uint3(asuint(neighborCell.x), asuint(neighborCell.y), planeSalt);
            const uint bits = surfaceGrainHashBits(hashKey);
            const float2 jitter = float2(float(bits & 0xFFFu), float((bits >> 12u) & 0xFFFu)) * (0.82 / 4095.0) + 0.09;
            const float2 candidateDelta = float2(float(offsetX), float(offsetY)) + jitter - localFraction;
            neighborDeltas[flatIndex] = candidateDelta;
            const float distanceSquared = dot(candidateDelta, candidateDelta);
            if (distanceSquared < closestDistanceSquared) {
                closestDistanceSquared = distanceSquared;
                closestFlatIndex = flatIndex;
                closestDelta = candidateDelta;
                closestCellIdentifier = hashKey;
            }
            ++flatIndex;
        }
    }

    float minimumEdgeDistance = 1.0e6;
    float2 edgeBevelDirection = float2(0.0, 0.0);
    [unroll]
    for (int neighborIndex = 0; neighborIndex < 9; ++neighborIndex) {
        if (neighborIndex == closestFlatIndex) {
            continue;
        }
        const float2 neighborDelta = neighborDeltas[neighborIndex];
        const float2 separation = neighborDelta - closestDelta;
        const float separationSquared = dot(separation, separation);
        if (separationSquared > 1.0e-10) {
            const float2 separationUnit = separation * rsqrt(separationSquared);
            const float borderDistance = dot(0.5 * (closestDelta + neighborDelta), separationUnit);
            if (borderDistance < minimumEdgeDistance) {
                minimumEdgeDistance = borderDistance;
                edgeBevelDirection = separationUnit;
            }
        }
    }

    const uint cellBits = surfaceGrainHashBits(closestCellIdentifier + uint3(719u, 1543u, 37u));
    const float2 cellTilt =
        float2(float(cellBits & 0x3FFu), float((cellBits >> 10u) & 0x3FFu)) * (2.0 / 1023.0) - 1.0;
    const float cellTone = float((cellBits >> 20u) & 0x3FFu) * (2.0 / 1023.0) - 1.0;

    VoronoiRockFacetSample sample;
    sample.edgeDistance = saturate(minimumEdgeDistance);
    sample.bevelGradientPlane = edgeBevelDirection;
    sample.cellTiltPlane = cellTilt;
    sample.cellToneSigned = cellTone;
    return sample;
}

void accumulateVoronoiAxisProjection(
    int axisIndex, float axisWeight, uint3 biasedVoxelCell, float3 voxelFraction, float cellsPerMeter,
    float cellSizeMeters, float2 warpOffsetCells, uint scaleSalt, float bevelWidthFraction, float facetTiltStrength,
    float bevelSlopeStrength, float toneWeight,
    inout float heightAccumulated, inout float3 gradientAccumulated, inout float facetToneAccumulated
) {
    if (axisWeight <= 1.0e-3) {
        return;
    }
    const uint2 planeCellsUnsigned =
        axisIndex == 1 ? biasedVoxelCell.xz : (axisIndex == 0 ? biasedVoxelCell.zy : biasedVoxelCell.xy);
    const float2 planeLocalMeters =
        (axisIndex == 1 ? voxelFraction.xz : (axisIndex == 0 ? voxelFraction.zy : voxelFraction.xy)) / cellsPerMeter;
    const float cellsPerUnit = 1.0 / (cellSizeMeters * cellsPerMeter);
    const uint2 wrappedOrigin = planeCellsUnsigned & 0x00FFFFFFu;
    const float2 rawCoordinate = float2(wrappedOrigin) * cellsPerUnit + planeLocalMeters / cellSizeMeters + warpOffsetCells;
    const float2 floorCoordinate = floor(rawCoordinate);
    const VoronoiRockFacetSample facet = evaluateVoronoiPlaneFacets(
        int2(floorCoordinate), rawCoordinate - floorCoordinate, scaleSalt + uint(axisIndex) * 97u);

    // Ink-free angular rock cleavage facet normal tilt (zero dark crack outlines or Voronoi cell-border ink).
    const float facetInteriorWeight = smoothstep(0.0, 0.14, facet.edgeDistance);
    const float softFacetBevel =
        (1.0 - smoothstep(0.02, bevelWidthFraction * 2.2, facet.edgeDistance)) * smoothstep(0.0, 0.03, facet.edgeDistance);
    const float2 planeGradient =
        facet.cellTiltPlane * (facetTiltStrength * facetInteriorWeight) -
        facet.bevelGradientPlane * (bevelSlopeStrength * softFacetBevel);

    const float3 chartGradient = axisIndex == 1
        ? float3(planeGradient.x, 0.0, planeGradient.y)
        : (axisIndex == 0 ? float3(0.0, planeGradient.y, planeGradient.x)
                          : float3(planeGradient.x, planeGradient.y, 0.0));

    heightAccumulated += (0.16 * facet.cellToneSigned * facetInteriorWeight) * axisWeight;
    gradientAccumulated += chartGradient * axisWeight;
    facetToneAccumulated += (facet.cellToneSigned * 0.42 * facetInteriorWeight) * toneWeight * axisWeight;
}

void accumulateStratigraphicBeddingField(
    float beddingAnisotropy, float beddingExposureShare, float stratigraphicHeightMeters,
    float3 stratigraphicGradientDirectionChart, float stratigraphicBandPhase, float4 macroField, float macroBandWeight,
    float4 mediumFieldPrimary, float mediumBandWeight, float stratigraphicFootprintMeters,
    inout float heightAccumulated, inout float3 gradientAccumulated, out float beddingAlbedoSignalOut,
    out float beddingCavitySignalOut
) {
    beddingAlbedoSignalOut = 0.0;
    beddingCavitySignalOut = 0.0;
    if (beddingAnisotropy <= 0.04) {
        return;
    }
    const float strataWarpMeters =
        2.8 * macroField.x * macroBandWeight + 0.45 * mediumFieldPrimary.x * mediumBandWeight;
    const float3 strataWarpGradient =
        2.8 * macroField.yzw * macroBandWeight + 0.45 * mediumFieldPrimary.yzw * mediumBandWeight;
    const float warpedElevationMeters = stratigraphicHeightMeters + strataWarpMeters;
    const float wallBeddingStrength = beddingAnisotropy * beddingExposureShare;

    const float macroStrataNyquist = evaluateNyquistAttenuationWeight(9.5, stratigraphicFootprintMeters);
    const float mesoStrataNyquist = evaluateNyquistAttenuationWeight(2.4, stratigraphicFootprintMeters);
    const float fineStrataNyquist = evaluateNyquistAttenuationWeight(0.52, stratigraphicFootprintMeters);

    float strataValue = 0.0;
    float strataVerticalSlope = 0.0;
    if (macroStrataNyquist > 1.0e-3) {
        const float2 macroBed = evaluateStratigraphicBedProfileOneDimensional(warpedElevationMeters, 9.5, 41u);
        strataValue += macroBed.x * 0.52 * macroStrataNyquist;
        strataVerticalSlope += macroBed.y * 1.65 * macroStrataNyquist;
    }
    if (mesoStrataNyquist > 1.0e-3) {
        const float2 mesoBed = evaluateStratigraphicBedProfileOneDimensional(warpedElevationMeters, 2.4, 157u);
        strataValue += mesoBed.x * 0.32 * mesoStrataNyquist;
        strataVerticalSlope += mesoBed.y * 0.62 * mesoStrataNyquist;
    }
    if (fineStrataNyquist > 1.0e-3) {
        const float2 fineBed = evaluateStratigraphicBedProfileOneDimensional(warpedElevationMeters, 0.52, 389u);
        strataValue += fineBed.x * 0.14 * fineStrataNyquist;
        strataVerticalSlope += fineBed.y * 0.18 * fineStrataNyquist;
    }

    const float3 bedGradient = (stratigraphicGradientDirectionChart + strataWarpGradient * 0.25) * strataVerticalSlope;
    heightAccumulated += strataValue * (0.20 * wallBeddingStrength);
    gradientAccumulated += bedGradient * wallBeddingStrength;
    beddingAlbedoSignalOut = strataValue * wallBeddingStrength;
    beddingCavitySignalOut = (1.0 - smoothstep(-0.58, 0.12, strataValue)) * wallBeddingStrength * 0.45;
}

// Organic wind-sculpted sastrugi and sand drift relief using non-periodic wind-stretched 3D gradient noise
// (eliminates artificial corduroy scanlines while preserving natural wind-oriented dune and snow ripples).
void accumulateAnisotropicWindDriftField(
    float directionalRippleWeight, float horizontalPlaneTriplanarWeight, float3 materialCoordinatesMeters,
    float4 macroField, float macroBandWeight, float horizontalFootprintMeters,
    inout float heightAccumulated, inout float3 gradientAccumulated, inout float clastCavitySignal
) {
    if (directionalRippleWeight <= 0.04) {
        return;
    }
    const float driftStrength = directionalRippleWeight * (0.20 + 0.80 * horizontalPlaneTriplanarWeight);
    const float2 windAlongAxis = float2(0.8480481, 0.5299193);
    const float2 windAcrossAxis = float2(-0.5299193, 0.8480481);
    const float alongMeters = dot(materialCoordinatesMeters.xz, windAlongAxis);
    const float acrossMeters = dot(materialCoordinatesMeters.xz, windAcrossAxis);

    const float sastrugiNyquist = evaluateNyquistAttenuationWeight(6.0, horizontalFootprintMeters);
    if (sastrugiNyquist > 1.0e-3) {
        const float3 stretchedCoordinate = float3(
            alongMeters * 0.065 + 0.45 * macroField.x * macroBandWeight,
            materialCoordinatesMeters.y * 0.08,
            acrossMeters * 0.24);
        const float4 driftSample =
            evaluateQuinticGradientNoiseThreeDimensional(uint3(0x20000123u, 0x20000457u, 0x20000899u), stretchedCoordinate);
        const float2 planeSlope = windAlongAxis * (driftSample.y * 0.065) + windAcrossAxis * (driftSample.w * 0.24);
        heightAccumulated += driftSample.x * (0.16 * driftStrength * sastrugiNyquist);
        gradientAccumulated += float3(planeSlope.x, 0.0, planeSlope.y) * (1.25 * driftStrength * sastrugiNyquist);
        clastCavitySignal += (1.0 - smoothstep(-0.55, 0.15, driftSample.x)) * driftStrength * sastrugiNyquist * 0.24;
    }
    const float fineRippleNyquist = evaluateNyquistAttenuationWeight(0.45, horizontalFootprintMeters);
    if (fineRippleNyquist > 1.0e-3) {
        const float3 fineCoordinate = float3(alongMeters * 0.55, materialCoordinatesMeters.y * 0.35, acrossMeters * 2.40);
        const float4 fineSample =
            evaluateQuinticGradientNoiseThreeDimensional(uint3(0x20000311u, 0x20000733u, 0x20000B77u), fineCoordinate);
        const float2 fineSlope = windAlongAxis * (fineSample.y * 0.55) + windAcrossAxis * (fineSample.w * 2.40);
        heightAccumulated += fineSample.x * (0.09 * driftStrength * fineRippleNyquist);
        gradientAccumulated += float3(fineSlope.x, 0.0, fineSlope.y) * (0.085 * driftStrength * fineRippleNyquist);
    }
}

float evaluateSnowCrystalSparkleSignal(float crystalSparkleStrength, float3 materialCoordinatesMeters,
                                       uint4 surfaceGrid, float3 viewDirectionChartUnit,
                                       float horizontalFootprintMeters) {
    if (crystalSparkleStrength <= 1.0e-3) {
        return 0.0;
    }
    const float sparkleBandFade = evaluateNyquistAttenuationWeight(0.32, horizontalFootprintMeters);
    if (sparkleBandFade <= 1.0e-3) {
        return 0.0;
    }
    const float3 crystalLatticePosition = materialCoordinatesMeters * 9.5 + viewDirectionChartUnit * 0.42;
    const uint3 crystalCell =
        asuint(int3(floor(crystalLatticePosition))) + uint3(surfaceGrid.x * 3u, 0x20000000u, surfaceGrid.y * 3u);
    const float crystalRandom = surfaceGrainHash(crystalCell);
    return smoothstep(0.84, 0.992, crystalRandom) * crystalSparkleStrength * sparkleBandFade;
}
