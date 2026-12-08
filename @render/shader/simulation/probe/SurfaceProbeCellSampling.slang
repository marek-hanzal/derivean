#pragma once

#include "simulation/surface/HorizonSeamMorph.slang"


float2 evaluateLivePlanetDelaunaySurfaceDynamics(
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
    return float2(
        sample.nonnegativeWeights.x * e0 + sample.nonnegativeWeights.y * e1 + sample.nonnegativeWeights.z * e2,
        sample.nonnegativeWeights.x * s0.thermalAndRates.z + sample.nonnegativeWeights.y * s1.thermalAndRates.z + sample.nonnegativeWeights.z * s2.thermalAndRates.z
    ) * sample.inverseWeightSum;
}

uint selectDomainForOffset(float eastMeters, float northMeters) {
    for (uint domainIndex = 0u; domainIndex < 3u; ++domainIndex) {
        const float halfSpanMeters = 256.0 * uniforms.domainSpacingsMeters[domainIndex];
        const float shiftedEastMeters = eastMeters + uniforms.domainRemainderEastMeters[domainIndex];
        const float shiftedNorthMeters = northMeters + uniforms.domainRemainderNorthMeters[domainIndex];
        if (abs(shiftedEastMeters) < halfSpanMeters && abs(shiftedNorthMeters) < halfSpanMeters) {
            return domainIndex;
        }
    }
    return 3u;
}

SurfaceCellState readSurfaceProbeCell(uint domainIndex, uint2 cell) {
    return surfaceStates[domainIndex * kCellsPerDomain + cell.y * kDomainDimension + cell.x];
}

// Free-surface height and its stored rate use the same D3 blend with the live planet.
float2 evaluateCellRawSurfaceDynamics(
    uint domainIndex,
    int eastCell,
    int northCell,
    out SurfaceCellState outState
) {
    const uint ce = uint(clamp(eastCell, 0, 511));
    const uint cn = uint(clamp(northCell, 0, 511));
    outState = readSurfaceProbeCell(domainIndex, uint2(ce, cn));

    const float planetRefDepth = uniforms.playerPositionAndPadding.z;
    float2 surfaceDynamics = float2(
        computeLocalSurfaceColumnElevationMeters(
            domainIndex, outState.substrateAndMaterial.x, outState.depthMomentumTemperature.x,
            uniforms.domainReferenceDepthsMeters[domainIndex], outState.precisionAndThermodynamics.w, planetRefDepth
        ),
        outState.enthalpyAndRates.y
    );

    const uint seamTriCount = asuint(uniforms.playerPositionAndPadding.w);
    if (domainIndex == 3u && seamTriCount > 0u) {
        const float spacing = uniforms.domainSpacingsMeters[3];
        const float halfSpan = 256.0 * spacing;
        const float domainLocalEast = (float(ce) + 0.5) * spacing - halfSpan;
        const float domainLocalNorth = (float(cn) + 0.5) * spacing - halfSpan;
        const float domainEdgeRadius = max(abs(domainLocalEast), abs(domainLocalNorth));
        if (domainEdgeRadius > horizonSeamMorphStartMeters) {
            const float smoothMorph = computeHorizonSeamMorphWeight(domainEdgeRadius);
            const float centerEast = domainLocalEast - uniforms.domainRemainderEastMeters[3];
            const float centerNorth = domainLocalNorth - uniforms.domainRemainderNorthMeters[3];
            const float2 planetDynamics = evaluateLivePlanetDelaunaySurfaceDynamics(
                centerEast,
                centerNorth,
                uniforms.rayOriginMeters.w,
                planetRefDepth,
                seamTriCount
            );
            surfaceDynamics = lerp(surfaceDynamics, planetDynamics, smoothMorph);
        }
    }
    return surfaceDynamics;
}
