#pragma once

#include "simulation/surface/HorizonSeamMorph.slang"


float evaluateLivePlanetDelaunayElevationMeters(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float planetRefDepthMeters,
    uint triangleCount
) {
    const float3 direction = projectHorizonOffsetToUnitDirection(
        localEastMeters, localNorthMeters, planetRadiusMeters, true
    );
    const HorizonSeamSample sample = findHorizonSeamSample(horizonSeamTriangles, triangleCount, direction);
    const PlanetCellState s0 = planetCellStates[sample.cellIndices.x];
    const PlanetCellState s1 = planetCellStates[sample.cellIndices.y];
    const PlanetCellState s2 = planetCellStates[sample.cellIndices.z];
    const float e0 = computePlanetarySurfaceColumnElevationMeters(
        s0.substrateAndMaterial.x, s0.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e1 = computePlanetarySurfaceColumnElevationMeters(
        s1.substrateAndMaterial.x, s1.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e2 = computePlanetarySurfaceColumnElevationMeters(
        s2.substrateAndMaterial.x, s2.depthAndMomentum.x, planetRefDepthMeters
    );
    return (sample.nonnegativeWeights.x * sample.inverseWeightSum) * e0 + (sample.nonnegativeWeights.y * sample.inverseWeightSum) * e1 + (sample.nonnegativeWeights.z * sample.inverseWeightSum) * e2;
}

SampledColumnPoint sampleColumnPoint(
    uint domainIndex,
    int eastCell,
    int northCell,
    float cellSpacingMeters,
    float referenceDepthMeters,
    float verticalQuantizationMeters,
    float planetRadiusMeters
) {
    const uint clampedEast = uint(clamp(eastCell, 0, 511));
    const uint clampedNorth = uint(clamp(northCell, 0, 511));
    const uint flatIndex = domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
    const SurfaceCellState state = surfaceStates[flatIndex];

    float rawElevationOffset = computeLocalSurfaceColumnElevationMeters(
        domainIndex, state.substrateAndMaterial.x, state.depthMomentumTemperature.x,
        referenceDepthMeters, state.precisionAndThermodynamics.w, uniforms.planetReferenceFluidDepthMeters
    );

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float domainLocalEastMeters = (float(clampedEast) + 0.5) * cellSpacingMeters - halfSpanMeters;
    const float domainLocalNorthMeters = (float(clampedNorth) + 0.5) * cellSpacingMeters - halfSpanMeters;
    const float centerEastMeters = domainLocalEastMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float centerNorthMeters = domainLocalNorthMeters - uniforms.domainRemainderNorthMeters[domainIndex];

    // Smoothly morph Domain 3's outer collar (11.5 km .. 16.256 km) onto the exact live GPU planetary Delaunay
    // elevation so D3 hands off to the N=48 horizon mesh with sub-meter continuity (#108).
    if (domainIndex == 3u && uniforms.horizonSeamTriangleCount > 0u) {
        const float domainEdgeRadius = max(abs(domainLocalEastMeters), abs(domainLocalNorthMeters));
        if (domainEdgeRadius > horizonSeamMorphStartMeters) {
            const float smoothMorph = computeHorizonSeamMorphWeight(domainEdgeRadius);
            const float planetElev = evaluateLivePlanetDelaunayElevationMeters(
                centerEastMeters,
                centerNorthMeters,
                planetRadiusMeters,
                uniforms.planetReferenceFluidDepthMeters,
                uniforms.horizonSeamTriangleCount
            );
            rawElevationOffset = lerp(rawElevationOffset, planetElev, smoothMorph);
        }
    }

    const float gpuMaterialIndex = state.substrateAndMaterial.y;
    const bool usesBlocks = usesRigidSurfaceBlocks(domainIndex, gpuMaterialIndex, uniforms.rigidSurfaceMaterialSlots);
    const float quantizedOffset = surfaceBlockElevationMeters(rawElevationOffset, verticalQuantizationMeters, usesBlocks);
    const float curvatureDrop = computeCurvatureDropMeters(centerEastMeters, centerNorthMeters, planetRadiusMeters);

    SampledColumnPoint p;
    p.continuousCurvedHeight = rawElevationOffset - curvatureDrop;
    p.quantizedCurvedHeight = quantizedOffset - curvatureDrop;
    p.rawElevationOffset = rawElevationOffset;
    p.quantizedOffset = quantizedOffset;
    p.temperatureKelvin = state.depthMomentumTemperature.w;
    p.gpuMaterialIndex = gpuMaterialIndex;
    p.usesRigidBlocks = usesBlocks;
    return p;
}

// Evaluates the exact shared corner height, temperature, and authoritative 2x2 slope normal (with
// spherical curvature tilt) for the 4 cells (s00, s10, s01, s11) meeting at (cornerEast, cornerNorth).
// Because all 4 incident cells pass the exact same 4 samples, corners on smooth terrain are bit-identical
// with zero cracks, while sharp cliffs (> cliffThreshold) preserve crisp vertical cliff faces (#108).
void evaluateSharedCorner(
    SampledColumnPoint s00,
    SampledColumnPoint s10,
    SampledColumnPoint s01,
    SampledColumnPoint s11,
    float ownContinuousHeight,
    float ownTemperature,
    float cellSpacingMeters,
    float cornerEastMeters,
    float cornerNorthMeters,
    float planetRadiusMeters,
    float cliffThresholdMeters,
    out float cornerHeightOut,
    out float cornerTempOut,
    out float3 cornerNormalOut
) {
    const float4 elevations = float4(s00.rawElevationOffset, s10.rawElevationOffset, s01.rawElevationOffset, s11.rawElevationOffset);
    const float sphereTiltX = cornerEastMeters / planetRadiusMeters;
    const float sphereTiltZ = -cornerNorthMeters / planetRadiusMeters;

    if (canShareSurfaceCorner(elevations, cliffThresholdMeters)) {
        cornerHeightOut = averageSharedSurfaceCornerHeightMeters(
            float4(s00.continuousCurvedHeight, s10.continuousCurvedHeight, s01.continuousCurvedHeight, s11.continuousCurvedHeight)
        );
        cornerTempOut = 0.25 * (
            s00.temperatureKelvin + s10.temperatureKelvin +
            s01.temperatureKelvin + s11.temperatureKelvin
        );
        const float dH_dEast =
            ((s10.rawElevationOffset + s11.rawElevationOffset) - (s00.rawElevationOffset + s01.rawElevationOffset)) /
            (2.0 * cellSpacingMeters);
        const float dH_dNorth =
            ((s01.rawElevationOffset + s11.rawElevationOffset) - (s00.rawElevationOffset + s10.rawElevationOffset)) /
            (2.0 * cellSpacingMeters);
        cornerNormalOut = normalize(float3(-dH_dEast + sphereTiltX, 1.0, dH_dNorth + sphereTiltZ));
    } else {
        cornerHeightOut = ownContinuousHeight;
        cornerTempOut = ownTemperature;
        cornerNormalOut = normalize(float3(sphereTiltX, 1.0, sphereTiltZ));
    }
}

float computeDomain0SmoothMorph(float cornerEastMeters, float cornerNorthMeters) {
    const float halfSpan = 256.0 * uniforms.domainSpacingsMeters[0];
    const float2 domainLocalCorner = float2(
        cornerEastMeters + uniforms.domainRemainderEastMeters[0],
        cornerNorthMeters + uniforms.domainRemainderNorthMeters[0]
    );
    return surfaceBlockToSharedCornerWeight(domainLocalCorner, halfSpan);
}
