struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyRatesPhase;
};

// Compact 32-byte GPU render quad emitted exclusively for frustum-visible, exposed faces.
struct SurfaceRenderQuad {
    float4 boundsAndFaceSlot;        // x = minEast, y = minWorldSouth, z = cellSpacingMeters, w = faceSlotFloat (0..4)
    float4 heightsThermalOcclusion;  // x = bottomHeight, y = topHeight, z = temperatureKelvin, w = ambientOcclusionFactor
};

struct SurfaceCullUniforms {
    float4 frustumPlanes[6];
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainQuantizationMeters;
    float4 domainSealDropsMeters;
    float4 cameraPositionAndPlanetRadius; // xyz = cameraPositionMeters, w = planetRadiusMeters
    uint maximumQuadCapacity;
    uint reservedPadding0;
    uint reservedPadding1;
    uint reservedPadding2;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceCullUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads : register(u0, space1);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u1, space1);
#else
ConstantBuffer<SurfaceCullUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads;
RWStructuredBuffer<uint> indirectDrawCommandWords;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

float computeCurvatureDropMeters(float centerEastMeters, float centerNorthMeters, float planetRadiusMeters) {
    const float distanceSquaredMeters = centerEastMeters * centerEastMeters + centerNorthMeters * centerNorthMeters;
    return (distanceSquaredMeters / (2.0 * planetRadiusMeters)) *
           (1.0 - distanceSquaredMeters / (12.0 * planetRadiusMeters * planetRadiusMeters));
}

float computeQuantizedCurvedHeight(
    uint domainIndex,
    int eastCell,
    int northCell,
    float cellSpacingMeters,
    float referenceDepthMeters,
    float verticalQuantizationMeters,
    float planetRadiusMeters,
    out float temperatureKelvinOut
) {
    const uint clampedEast = uint(clamp(eastCell, 0, 511));
    const uint clampedNorth = uint(clamp(northCell, 0, 511));
    const uint flatIndex = domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
    const SurfaceCellState state = surfaceStates[flatIndex];

    const float depthMeters = max(state.depthMomentumTemperature.x, 0.05);
    const float rawElevationOffset = depthMeters - referenceDepthMeters;
    const float quantizedOffset = floor(rawElevationOffset / verticalQuantizationMeters) * verticalQuantizationMeters;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float centerEastMeters = (float(clampedEast) + 0.5) * cellSpacingMeters - halfSpanMeters;
    const float centerNorthMeters = (float(clampedNorth) + 0.5) * cellSpacingMeters - halfSpanMeters;

    temperatureKelvinOut = state.depthMomentumTemperature.w;
    return quantizedOffset - computeCurvatureDropMeters(centerEastMeters, centerNorthMeters, planetRadiusMeters);
}

// GPU-driven frustum + back-face + exposed-riser culling across all 1,048,576 columns (Gribb & Hartmann 2001).
// Eliminates 30x redundant vertex-shader neighbor fetches and ~85% of invisible/behind-camera geometry.
[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastCell = dispatchThreadIdentifier.x;
    const uint northCell = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastCell >= kDomainDimension || northCell >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    // Exact 8:1 flush cutout for Domains 1..3: inner 64x64 cells [224..287] are rendered at 8x finer resolution.
    if (domainIndex > 0u && eastCell >= 224u && eastCell < 288u && northCell >= 224u && northCell < 288u) {
        return;
    }

    const float cellSpacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float verticalQuantizationMeters = uniforms.domainQuantizationMeters[domainIndex];
    const float sealDropMeters = uniforms.domainSealDropsMeters[domainIndex];
    const float planetRadiusMeters = uniforms.cameraPositionAndPlanetRadius.w;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float minimumEastMeters = float(eastCell) * cellSpacingMeters - halfSpanMeters;
    const float maximumEastMeters = minimumEastMeters + cellSpacingMeters;
    const float minimumNorthMeters = float(northCell) * cellSpacingMeters - halfSpanMeters;
    const float maximumNorthMeters = minimumNorthMeters + cellSpacingMeters;
    const float minimumWorldSouthMeters = -maximumNorthMeters;
    const float maximumWorldSouthMeters = -minimumNorthMeters;

    const float centerEastMeters = minimumEastMeters + 0.5 * cellSpacingMeters;
    const float centerNorthMeters = minimumNorthMeters + 0.5 * cellSpacingMeters;
    const float approximateHeightMeters = -computeCurvatureDropMeters(centerEastMeters, centerNorthMeters, planetRadiusMeters);
    const float3 boundingSphereCenter = float3(centerEastMeters, approximateHeightMeters, -centerNorthMeters);
    const float boundingSphereRadius = cellSpacingMeters * 0.9 + 6.0;

    // Early 6-plane frustum cull before fetching any neighbor states from GPU VRAM.
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = uniforms.frustumPlanes[planeIndex];
        if (dot(plane.xyz, boundingSphereCenter) + plane.w < -boundingSphereRadius) {
            return;
        }
    }

    float temperatureKelvin = 2250.0;
    const float surfaceElevationMeters = computeQuantizedCurvedHeight(
        domainIndex, int(eastCell), int(northCell), cellSpacingMeters, referenceDepthMeters,
        verticalQuantizationMeters, planetRadiusMeters, temperatureKelvin
    );

    float ignoredTemperature = 0.0;
    const float eastNeighborHeight = (eastCell + 1u < kDomainDimension)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell) + 1, int(northCell), cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature)
        : (surfaceElevationMeters - sealDropMeters);
    const float westNeighborHeight = (eastCell > 0u)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell) - 1, int(northCell), cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature)
        : (surfaceElevationMeters - sealDropMeters);
    const float northNeighborHeight = (northCell + 1u < kDomainDimension)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell), int(northCell) + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature)
        : (surfaceElevationMeters - sealDropMeters);
    const float southNeighborHeight = (northCell > 0u)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell), int(northCell) - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature)
        : (surfaceElevationMeters - sealDropMeters);

    const float3 cameraPosition = uniforms.cameraPositionAndPlanetRadius.xyz;
    const bool emitEastWall = (surfaceElevationMeters > eastNeighborHeight + 1.0e-4) && (cameraPosition.x > maximumEastMeters);
    const bool emitWestWall = (surfaceElevationMeters > westNeighborHeight + 1.0e-4) && (cameraPosition.x < minimumEastMeters);
    const bool emitNorthWall = (surfaceElevationMeters > northNeighborHeight + 1.0e-4) && (cameraPosition.z < minimumWorldSouthMeters);
    const bool emitSouthWall = (surfaceElevationMeters > southNeighborHeight + 1.0e-4) && (cameraPosition.z > maximumWorldSouthMeters);

    const uint emittedQuadCount =
        1u + (emitEastWall ? 1u : 0u) + (emitWestWall ? 1u : 0u) + (emitNorthWall ? 1u : 0u) + (emitSouthWall ? 1u : 0u);

    uint baseVertexOffset = 0u;
    InterlockedAdd(indirectDrawCommandWords[0], emittedQuadCount * 6u, baseVertexOffset);
    uint writeQuadIndex = baseVertexOffset / 6u;
    if (writeQuadIndex + emittedQuadCount > uniforms.maximumQuadCapacity) {
        return;
    }

    const float raisedNeighborCount =
        (eastNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0) +
        (westNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0) +
        (northNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0) +
        (southNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0);

    SurfaceRenderQuad topQuad;
    topQuad.boundsAndFaceSlot = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, 0.0);
    topQuad.heightsThermalOcclusion = float4(
        surfaceElevationMeters,
        surfaceElevationMeters,
        temperatureKelvin,
        1.0 - 0.08 * raisedNeighborCount
    );
    visibleQuads[writeQuadIndex++] = topQuad;

    if (emitEastWall) {
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndFaceSlot = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, 1.0);
        sideQuad.heightsThermalOcclusion = float4(eastNeighborHeight, surfaceElevationMeters, temperatureKelvin, 0.94);
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
    if (emitWestWall) {
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndFaceSlot = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, 2.0);
        sideQuad.heightsThermalOcclusion = float4(westNeighborHeight, surfaceElevationMeters, temperatureKelvin, 0.92);
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
    if (emitNorthWall) {
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndFaceSlot = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, 3.0);
        sideQuad.heightsThermalOcclusion = float4(northNeighborHeight, surfaceElevationMeters, temperatureKelvin, 0.93);
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
    if (emitSouthWall) {
        SurfaceRenderQuad sideQuad;
        sideQuad.boundsAndFaceSlot = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, 4.0);
        sideQuad.heightsThermalOcclusion = float4(southNeighborHeight, surfaceElevationMeters, temperatureKelvin, 0.95);
        visibleQuads[writeQuadIndex++] = sideQuad;
    }
}
