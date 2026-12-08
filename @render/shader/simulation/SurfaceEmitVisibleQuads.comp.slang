// Emits the shared terrain geometry for camera and light frusta, including LOD morphs and watertight risers, with camera normals and submergence sampled from the same GPU columns (1255 lines).
#include "world/CameraSubmergenceState.slang"
#include "world/SurfaceGeometryCommon.slang"
#include "simulation/PhaseEquilibriumCommon.slang"
#include "simulation/RadiativeTransferCommon.slang"
#include "simulation/SurfaceColumnElevation.slang"
#include "world/SurfaceRenderQuadCommon.slang"
#include "world/SurfaceQuadDrawCommand.slang"
struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

struct HorizonSeamTriangle {
    float4 dualBasis0AndCell0Bits;
    float4 dualBasis1AndCell1Bits;
    float4 dualBasis2AndCell2Bits;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
};

struct SurfaceCullUniforms {
    float4 frustumPlanes[6];
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainQuantizationMeters;
    float4 domainSealDropsMeters;
    float4 domainRemainderEastMeters;
    float4 domainRemainderNorthMeters;
    float4 cameraPositionAndPlanetRadius;
    uint4 rigidSurfaceMaterialSlots;
    float4 shadowLightDirectionAndMode; // xyz = direction toward the light, w = shadow pass
    uint maximumQuadCapacity;
    float planetReferenceFluidDepthMeters;
    uint horizonSeamTriangleCount;
    uint reservedPadding2;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceCullUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t2, space0);
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads : register(u0, space1);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u1, space1);
RWStructuredBuffer<CameraSubmergenceState> cameraSubmergenceState : register(u2, space1);
#else
ConstantBuffer<SurfaceCullUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles;
StructuredBuffer<PlanetCellState> planetCellStates;
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads;
RWStructuredBuffer<uint> indirectDrawCommandWords;
RWStructuredBuffer<CameraSubmergenceState> cameraSubmergenceState;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

float computeCurvatureDropMeters(float centerEastMeters, float centerNorthMeters, float planetRadiusMeters) {
    const float distanceSquaredMeters = centerEastMeters * centerEastMeters + centerNorthMeters * centerNorthMeters;
    return (distanceSquaredMeters / (2.0 * planetRadiusMeters)) *
           (1.0 - distanceSquaredMeters / (12.0 * planetRadiusMeters * planetRadiusMeters));
}

struct SampledColumnPoint {
    float continuousCurvedHeight;
    float quantizedCurvedHeight;
    float rawElevationOffset;
    float quantizedOffset;
    float temperatureKelvin;
    float gpuMaterialIndex;
    bool usesRigidBlocks;
};

float evaluateLivePlanetDelaunayElevationMeters(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float planetRefDepthMeters,
    uint triangleCount
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float theta = distanceMeters / radius;
    const float sinc = computeAccurateSincGpu(theta);
    const float halfTheta = 0.5 * theta;
    const float halfSin = halfTheta * computeAccurateSincGpu(halfTheta);
    const float3 pEnu = float3(
        (localEastMeters / radius) * sinc,
        (localNorthMeters / radius) * sinc,
        1.0 - 2.0 * halfSin * halfSin
    );

    uint bestTriangle = 0u;
    float bestMinWeight = -1.0e30;
    float bestW0 = 1.0;
    float bestW1 = 0.0;
    float bestW2 = 0.0;
    for (uint triIdx = 0u; triIdx < triangleCount; ++triIdx) {
        const HorizonSeamTriangle tri = horizonSeamTriangles[triIdx];
        const float w0 = dot(pEnu, tri.dualBasis0AndCell0Bits.xyz);
        const float w1 = dot(pEnu, tri.dualBasis1AndCell1Bits.xyz);
        const float w2 = dot(pEnu, tri.dualBasis2AndCell2Bits.xyz);
        const float minW = min(w0, min(w1, w2));
        if (minW > bestMinWeight) {
            bestMinWeight = minW;
            bestTriangle = triIdx;
            bestW0 = w0;
            bestW1 = w1;
            bestW2 = w2;
            if (minW >= -1.0e-5) {
                break;
            }
        }
    }

    const HorizonSeamTriangle matched = horizonSeamTriangles[bestTriangle];
    const float cw0 = max(bestW0, 0.0);
    const float cw1 = max(bestW1, 0.0);
    const float cw2 = max(bestW2, 0.0);
    const float invSum = 1.0 / max(cw0 + cw1 + cw2, 1.0e-12);
    const float nw0 = cw0 * invSum;
    const float nw1 = cw1 * invSum;
    const float nw2 = cw2 * invSum;

    const PlanetCellState s0 = planetCellStates[asuint(matched.dualBasis0AndCell0Bits.w)];
    const PlanetCellState s1 = planetCellStates[asuint(matched.dualBasis1AndCell1Bits.w)];
    const PlanetCellState s2 = planetCellStates[asuint(matched.dualBasis2AndCell2Bits.w)];
    const float e0 = computePlanetarySurfaceColumnElevationMeters(
        s0.substrateAndMaterial.x, s0.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e1 = computePlanetarySurfaceColumnElevationMeters(
        s1.substrateAndMaterial.x, s1.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e2 = computePlanetarySurfaceColumnElevationMeters(
        s2.substrateAndMaterial.x, s2.depthAndMomentum.x, planetRefDepthMeters
    );
    return nw0 * e0 + nw1 * e1 + nw2 * e2;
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
        if (domainEdgeRadius > 11500.0) {
            const float morphU = clamp((domainEdgeRadius - 11500.0) / (16256.0 - 11500.0), 0.0, 1.0);
            const float smoothMorph = morphU * morphU * (3.0 - 2.0 * morphU);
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

uint packFaceMaterialOcclusion(uint materialIndex, uint faceSlot, float ambientOcclusion) {
    const uint aoByte = uint(clamp(round(ambientOcclusion * 255.0), 0.0, 255.0));
    return (materialIndex << 11u) | ((faceSlot & 7u) << 8u) | aoByte;
}

uint packNormalXZ16(float3 n) {
    const uint bx = uint(clamp(round((n.x * 0.5 + 0.5) * 255.0), 0.0, 255.0));
    const uint bz = uint(clamp(round((n.z * 0.5 + 0.5) * 255.0), 0.0, 255.0));
    return bx | (bz << 8u);
}

uint packTwoNormals32(float3 n0, float3 n1) {
    return packNormalXZ16(n0) | (packNormalXZ16(n1) << 16u);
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

float sampleDomain0ContinuousCornerHeight(
    int eastCorner,
    int northCorner,
    float spacingMeters,
    float referenceDepthMeters,
    float layerStepMeters,
    float planetRadiusMeters,
    float ownContinuousHeight
) {
    const SampledColumnPoint southwest = sampleColumnPoint(
        0u, eastCorner - 1, northCorner - 1, spacingMeters, referenceDepthMeters, layerStepMeters, planetRadiusMeters
    );
    const SampledColumnPoint southeast = sampleColumnPoint(
        0u, eastCorner, northCorner - 1, spacingMeters, referenceDepthMeters, layerStepMeters, planetRadiusMeters
    );
    const SampledColumnPoint northwest = sampleColumnPoint(
        0u, eastCorner - 1, northCorner, spacingMeters, referenceDepthMeters, layerStepMeters, planetRadiusMeters
    );
    const SampledColumnPoint northeast = sampleColumnPoint(
        0u, eastCorner, northCorner, spacingMeters, referenceDepthMeters, layerStepMeters, planetRadiusMeters
    );
    const float4 elevations = float4(
        southwest.rawElevationOffset, southeast.rawElevationOffset, northwest.rawElevationOffset, northeast.rawElevationOffset
    );
    const float4 heights = float4(
        southwest.continuousCurvedHeight, southeast.continuousCurvedHeight,
        northwest.continuousCurvedHeight, northeast.continuousCurvedHeight
    );
    return canShareSurfaceCorner(elevations, max(2.0, 2.0 * spacingMeters))
        ? averageSharedSurfaceCornerHeightMeters(heights)
        : ownContinuousHeight;
}

float computeDomain0SmoothMorph(float cornerEastMeters, float cornerNorthMeters) {
    const float halfSpan = 256.0 * uniforms.domainSpacingsMeters[0];
    const float2 domainLocalCorner = float2(
        cornerEastMeters + uniforms.domainRemainderEastMeters[0],
        cornerNorthMeters + uniforms.domainRemainderNorthMeters[0]
    );
    return surfaceBlockToSharedCornerWeight(domainLocalCorner, halfSpan);
}

// Samples the minimum continuous curved surface height along the adjacent finer domain's east/west rim
// overlapping [segMinWorldSouth, segMaxWorldSouth] (at most 8 fine cells per coarse edge, #88).
float sampleFineEastWestRimMinHeight(
    uint fineDomain,
    uint fineEastIndex,
    float segMinWorldSouth,
    float segMaxWorldSouth,
    float planetRadiusMeters
) {
    const float fineSpacing = uniforms.domainSpacingsMeters[fineDomain];
    const float fineRefDepth = uniforms.domainReferenceDepthsMeters[fineDomain];
    const float fineQuant = uniforms.domainQuantizationMeters[fineDomain];
    const float fineHalfSpan = 256.0 * fineSpacing;
    const float fineRemNorth = uniforms.domainRemainderNorthMeters[fineDomain];

    const float segMinNorth = -segMaxWorldSouth;
    const float segMaxNorth = -segMinWorldSouth;
    const int fnMin = clamp(int(floor((segMinNorth + fineHalfSpan + fineRemNorth) / fineSpacing + 1.0e-4)), 0, 511);
    const int fnMax = max(
        fnMin,
        clamp(int(ceil((segMaxNorth + fineHalfSpan + fineRemNorth) / fineSpacing - 1.0e-4)) - 1, 0, 511)
    );

    float minHeight = 1.0e30;
    for (int fn = fnMin; fn <= fnMax; ++fn) {
        const SampledColumnPoint p = sampleColumnPoint(
            fineDomain, int(fineEastIndex), fn, fineSpacing, fineRefDepth, fineQuant, planetRadiusMeters
        );
        minHeight = min(minHeight, min(p.continuousCurvedHeight, p.quantizedCurvedHeight));
    }
    return minHeight;
}

// Samples the minimum continuous curved surface height along the adjacent finer domain's north/south rim
// overlapping [segMinEast, segMaxEast] (at most 8 fine cells per coarse edge, #88).
float sampleFineNorthSouthRimMinHeight(
    uint fineDomain,
    uint fineNorthIndex,
    float segMinEast,
    float segMaxEast,
    float planetRadiusMeters
) {
    const float fineSpacing = uniforms.domainSpacingsMeters[fineDomain];
    const float fineRefDepth = uniforms.domainReferenceDepthsMeters[fineDomain];
    const float fineQuant = uniforms.domainQuantizationMeters[fineDomain];
    const float fineHalfSpan = 256.0 * fineSpacing;
    const float fineRemEast = uniforms.domainRemainderEastMeters[fineDomain];

    const int feMin = clamp(int(floor((segMinEast + fineHalfSpan + fineRemEast) / fineSpacing + 1.0e-4)), 0, 511);
    const int feMax = max(
        feMin,
        clamp(int(ceil((segMaxEast + fineHalfSpan + fineRemEast) / fineSpacing - 1.0e-4)) - 1, 0, 511)
    );

    float minHeight = 1.0e30;
    for (int fe = feMin; fe <= feMax; ++fe) {
        const SampledColumnPoint p = sampleColumnPoint(
            fineDomain, fe, int(fineNorthIndex), fineSpacing, fineRefDepth, fineQuant, planetRadiusMeters
        );
        minHeight = min(minHeight, min(p.continuousCurvedHeight, p.quantizedCurvedHeight));
    }
    return minHeight;
}

// Samples the adjacent coarser domain's curved surface height immediately outside a fine domain rim (#88).
float sampleCoarseOuterNeighborHeight(
    uint coarseDomain,
    float worldEastMeters,
    float worldNorthMeters,
    float planetRadiusMeters
) {
    const float coarseSpacing = uniforms.domainSpacingsMeters[coarseDomain];
    const float coarseRefDepth = uniforms.domainReferenceDepthsMeters[coarseDomain];
    const float coarseQuant = uniforms.domainQuantizationMeters[coarseDomain];
    const float coarseHalfSpan = 256.0 * coarseSpacing;
    const int ce = clamp(
        int(floor((worldEastMeters + coarseHalfSpan + uniforms.domainRemainderEastMeters[coarseDomain]) / coarseSpacing)),
        0,
        511
    );
    const int cn = clamp(
        int(floor((worldNorthMeters + coarseHalfSpan + uniforms.domainRemainderNorthMeters[coarseDomain]) / coarseSpacing)),
        0,
        511
    );
    const SampledColumnPoint p = sampleColumnPoint(
        coarseDomain, ce, cn, coarseSpacing, coarseRefDepth, coarseQuant, planetRadiusMeters
    );
    return min(p.continuousCurvedHeight, p.quantizedCurvedHeight);
}

float bilerpQuad(float sw, float se, float ne, float nw, float u, float v) {
    // Preserve exact bit-identical endpoints at u/v in {0, 1} so adjacent smooth quads never suffer
    // 1-ULP FMA pinholes at shared vertices (#108).
    const float south = (u <= 0.0) ? sw : ((u >= 1.0) ? se : lerp(sw, se, u));
    const float north = (u <= 0.0) ? nw : ((u >= 1.0) ? ne : lerp(nw, ne, u));
    return (v <= 0.0) ? south : ((v >= 1.0) ? north : lerp(south, north, v));
}

float2 resolveMixedSurfaceWallBottom(
    SampledColumnPoint adjacentColumn,
    float2 sharedHeights,
    bool2 hasCliff,
    float2 morphWeights,
    float2 wallTop
) {
    // At a true cliff the adjoining surface uses its own height. Otherwise its two edge
    // endpoints are the same shared corners already sampled for this quad.
    const float2 adjoiningContinuousHeights = float2(
        hasCliff.x ? adjacentColumn.continuousCurvedHeight : sharedHeights.x,
        hasCliff.y ? adjacentColumn.continuousCurvedHeight : sharedHeights.y
    );
    const float2 adjoiningTop = adjacentColumn.usesRigidBlocks
        ? lerp(adjacentColumn.quantizedCurvedHeight, adjoiningContinuousHeights, morphWeights)
        : adjoiningContinuousHeights;
    return min(adjoiningTop, wallTop);
}

struct PieceWallDecisions {
    bool emitEast;
    bool emitWest;
    bool emitNorth;
    bool emitSouth;
    float4 eastBounds;
    float4 westBounds;
    float4 northBounds;
    float4 southBounds;
    float2 eastBottom;
    float2 westBottom;
    float2 northBottom;
    float2 southBottom;
    float eastTopSouth;
    float eastTopNorth;
    float westTopNorth;
    float westTopSouth;
    float northTopEast;
    float northTopWest;
    float southTopWest;
    float southTopEast;
};

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastCell = dispatchThreadIdentifier.x;
    const uint northCell = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastCell >= kDomainDimension || northCell >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const bool shadowPass = uniforms.shadowLightDirectionAndMode.w > 0.5;
    if (!shadowPass && eastCell == 0u && northCell == 0u && domainIndex == 0u) {
        // Evaluate authoritative zero-latency free-surface elevation, material, and temperature at the
        // exact active camera column across D0..D3 in the resident GPU surface buffer frame (already
        // shifted on deferred-shift frames by WorldRenderer) so submergence optics and rendered terrain
        // geometry always share one unified coordinate frame (#127).
        const float cameraEastMeters = uniforms.cameraPositionAndPlanetRadius.x;
        const float cameraNorthMeters = -uniforms.cameraPositionAndPlanetRadius.z;
        const float cameraYMeters = uniforms.cameraPositionAndPlanetRadius.y;
        const float activePlanetRadiusMeters = max(uniforms.cameraPositionAndPlanetRadius.w, 1.0);

        uint cameraDomainIndex = 3u;
        for (uint candidateDomain = 0u; candidateDomain < 3u; ++candidateDomain) {
            const float candidateHalfSpan = 256.0 * uniforms.domainSpacingsMeters[candidateDomain];
            const float shiftedEast = cameraEastMeters + uniforms.domainRemainderEastMeters[candidateDomain];
            const float shiftedNorth = cameraNorthMeters + uniforms.domainRemainderNorthMeters[candidateDomain];
            if (abs(shiftedEast) < candidateHalfSpan && abs(shiftedNorth) < candidateHalfSpan) {
                cameraDomainIndex = candidateDomain;
                break;
            }
        }
        const float cameraDomainSpacingMeters = uniforms.domainSpacingsMeters[cameraDomainIndex];
        const float cameraDomainHalfSpanMeters = 256.0 * cameraDomainSpacingMeters;
        const float shiftedCameraEast =
            cameraEastMeters + uniforms.domainRemainderEastMeters[cameraDomainIndex];
        const float shiftedCameraNorth =
            cameraNorthMeters + uniforms.domainRemainderNorthMeters[cameraDomainIndex];
        if (abs(shiftedCameraEast) < cameraDomainHalfSpanMeters &&
            abs(shiftedCameraNorth) < cameraDomainHalfSpanMeters) {
            const float cellCoordinateEast =
                (shiftedCameraEast + cameraDomainHalfSpanMeters) / cameraDomainSpacingMeters;
            const float cellCoordinateNorth =
                (shiftedCameraNorth + cameraDomainHalfSpanMeters) / cameraDomainSpacingMeters;
            const int cameraCellEast = clamp(int(floor(cellCoordinateEast)), 0, 511);
            const int cameraCellNorth = clamp(int(floor(cellCoordinateNorth)), 0, 511);
            const float cameraReferenceDepthMeters = uniforms.domainReferenceDepthsMeters[cameraDomainIndex];
            const float cameraQuantizationMeters = uniforms.domainQuantizationMeters[cameraDomainIndex];
            const SampledColumnPoint sampledCameraColumn = sampleColumnPoint(
                cameraDomainIndex,
                cameraCellEast,
                cameraCellNorth,
                cameraDomainSpacingMeters,
                cameraReferenceDepthMeters,
                cameraQuantizationMeters,
                activePlanetRadiusMeters
            );
            float rawCameraSurfaceElevationMeters = sampledCameraColumn.rawElevationOffset;
            float2 surfaceSlope = -float2(cameraEastMeters, cameraNorthMeters) / activePlanetRadiusMeters;
            if (cameraDomainIndex >= 1u) {
                const float dualEast = cellCoordinateEast - 0.5;
                const float dualNorth = cellCoordinateNorth - 0.5;
                const int east0 = clamp(int(floor(dualEast)), 0, 511);
                const int north0 = clamp(int(floor(dualNorth)), 0, 511);
                const int east1 = min(east0 + 1, 511);
                const int north1 = min(north0 + 1, 511);
                const float fractionEast = clamp(dualEast - float(east0), 0.0, 1.0);
                const float fractionNorth = clamp(dualNorth - float(north0), 0.0, 1.0);
                const float height00 = sampleColumnPoint(
                    cameraDomainIndex, east0, north0, cameraDomainSpacingMeters,
                    cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters
                ).rawElevationOffset;
                const float height10 = sampleColumnPoint(
                    cameraDomainIndex, east1, north0, cameraDomainSpacingMeters,
                    cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters
                ).rawElevationOffset;
                const float height01 = sampleColumnPoint(
                    cameraDomainIndex, east0, north1, cameraDomainSpacingMeters,
                    cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters
                ).rawElevationOffset;
                const float height11 = sampleColumnPoint(
                    cameraDomainIndex, east1, north1, cameraDomainSpacingMeters,
                    cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters
                ).rawElevationOffset;
                const float minimumHeight = min(min(height00, height10), min(height01, height11));
                const float maximumHeight = max(max(height00, height10), max(height01, height11));
                const float cliffThresholdMeters = max(2.0, 2.0 * cameraDomainSpacingMeters);
                if ((maximumHeight - minimumHeight) <= cliffThresholdMeters) {
                    rawCameraSurfaceElevationMeters = lerp(
                        lerp(height00, height10, fractionEast),
                        lerp(height01, height11, fractionEast),
                        fractionNorth
                    );
                    surfaceSlope += float2(
                        lerp(height10 - height00, height11 - height01, fractionNorth),
                        lerp(height01 - height00, height11 - height10, fractionEast)
                    ) / cameraDomainSpacingMeters;
                }
            }
            float cameraSurfaceCurvedHeightMeters =
                rawCameraSurfaceElevationMeters -
                computeCurvatureDropMeters(cameraEastMeters, cameraNorthMeters, activePlanetRadiusMeters);
            if (cameraDomainIndex == 0u && !sampledCameraColumn.usesRigidBlocks) {
                const float ownHeight = sampledCameraColumn.continuousCurvedHeight;
                const float4 cornerHeights = float4(
                    sampleDomain0ContinuousCornerHeight(
                        cameraCellEast, cameraCellNorth, cameraDomainSpacingMeters,
                        cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters, ownHeight
                    ),
                    sampleDomain0ContinuousCornerHeight(
                        cameraCellEast + 1, cameraCellNorth, cameraDomainSpacingMeters,
                        cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters, ownHeight
                    ),
                    sampleDomain0ContinuousCornerHeight(
                        cameraCellEast + 1, cameraCellNorth + 1, cameraDomainSpacingMeters,
                        cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters, ownHeight
                    ),
                    sampleDomain0ContinuousCornerHeight(
                        cameraCellEast, cameraCellNorth + 1, cameraDomainSpacingMeters,
                        cameraReferenceDepthMeters, cameraQuantizationMeters, activePlanetRadiusMeters, ownHeight
                    )
                );
                const float2 fraction = float2(cellCoordinateEast - float(cameraCellEast), cellCoordinateNorth - float(cameraCellNorth));
                const float2 heightDeltasMeters = surfaceTriangleHeightDeltasMeters(cornerHeights, fraction);
                cameraSurfaceCurvedHeightMeters =
                    cornerHeights.x + fraction.x * heightDeltasMeters.x + fraction.y * heightDeltasMeters.y;
                surfaceSlope = heightDeltasMeters / cameraDomainSpacingMeters;
            }
            CameraSubmergenceState submergence;
            submergence.depthMeters = max(0.0, cameraSurfaceCurvedHeightMeters - cameraYMeters);
            submergence.materialIndex = sampledCameraColumn.gpuMaterialIndex;
            submergence.temperatureKelvin = sampledCameraColumn.temperatureKelvin;
            submergence.padding = 0.0;
            // The render frame's axes are east, up and south.
            submergence.outwardSurfaceNormal = float4(normalize(float3(-surfaceSlope.x, 1.0, surfaceSlope.y)), 0.0);
            cameraSubmergenceState[0] = submergence;
        } else {
            const CameraSubmergenceState dryCamera = {0.0, 0.0, 0.0, 0.0, float4(0.0, 1.0, 0.0, 0.0)};
            cameraSubmergenceState[0] = dryCamera;
        }
    }

    const float cellSpacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float verticalQuantizationMeters = uniforms.domainQuantizationMeters[domainIndex];
    const float sealDropMeters = uniforms.domainSealDropsMeters[domainIndex];
    const float planetRadiusMeters = uniforms.cameraPositionAndPlanetRadius.w;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    // Compute both endpoints from the shared integer cell index so cell(e).max == cell(e+1).min bit-for-bit (#108).
    const float minimumEastMeters =
        float(eastCell) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float maximumEastMeters =
        float(eastCell + 1u) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float minimumNorthMeters =
        float(northCell) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];
    const float maximumNorthMeters =
        float(northCell + 1u) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];
    const float minimumWorldSouthMeters = -maximumNorthMeters;
    const float maximumWorldSouthMeters = -minimumNorthMeters;

    const float clipEpsilon = 1.0e-5;
    // visiblePieces stores exact (minEast, minWorldSouth, maxEast, maxWorldSouth) bounds with zero ULP re-addition drift.
    float4 visiblePieces[4] = {
        float4(0.0, 0.0, 0.0, 0.0),
        float4(0.0, 0.0, 0.0, 0.0),
        float4(0.0, 0.0, 0.0, 0.0),
        float4(0.0, 0.0, 0.0, 0.0),
    };
    uint pieceCount = 0u;

    float fineMinEast = 0.0;
    float fineMaxEast = 0.0;
    float fineMinWorldSouth = 0.0;
    float fineMaxWorldSouth = 0.0;
    const uint fineDomain = (domainIndex > 0u) ? (domainIndex - 1u) : 0u;

    if (domainIndex == 0u) {
        visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, maximumEastMeters, maximumWorldSouthMeters);
        pieceCount = 1u;
    } else {
        const float fineHalfSpan = 256.0 * uniforms.domainSpacingsMeters[fineDomain];
        fineMinEast = -fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        fineMaxEast = fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        const float fineMinNorth = -fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        const float fineMaxNorth = fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        fineMinWorldSouth = -fineMaxNorth;
        fineMaxWorldSouth = -fineMinNorth;

        const float overlapMinEast = max(minimumEastMeters, fineMinEast);
        const float overlapMaxEast = min(maximumEastMeters, fineMaxEast);
        const float overlapMinSouth = max(minimumWorldSouthMeters, fineMinWorldSouth);
        const float overlapMaxSouth = min(maximumWorldSouthMeters, fineMaxWorldSouth);

        if (overlapMinEast >= overlapMaxEast - clipEpsilon || overlapMinSouth >= overlapMaxSouth - clipEpsilon) {
            visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, maximumEastMeters, maximumWorldSouthMeters);
            pieceCount = 1u;
        } else if (overlapMinEast <= minimumEastMeters + clipEpsilon &&
                   overlapMaxEast >= maximumEastMeters - clipEpsilon &&
                   overlapMinSouth <= minimumWorldSouthMeters + clipEpsilon &&
                   overlapMaxSouth >= maximumWorldSouthMeters - clipEpsilon) {
            return;
        } else {
            if (overlapMinEast > minimumEastMeters + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    minimumEastMeters,
                    minimumWorldSouthMeters,
                    overlapMinEast,
                    maximumWorldSouthMeters
                );
            }
            if (maximumEastMeters > overlapMaxEast + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMaxEast,
                    minimumWorldSouthMeters,
                    maximumEastMeters,
                    maximumWorldSouthMeters
                );
            }
            if (overlapMinSouth > minimumWorldSouthMeters + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMinEast,
                    minimumWorldSouthMeters,
                    overlapMaxEast,
                    overlapMinSouth
                );
            }
            if (maximumWorldSouthMeters > overlapMaxSouth + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMinEast,
                    overlapMaxSouth,
                    overlapMaxEast,
                    maximumWorldSouthMeters
                );
            }
            if (pieceCount == 0u) {
                return;
            }
        }
    }

    const uint reversedZNearPlaneIndex = 4u;
    // Stage 1 fast reject against purely vertical frustum planes (|plane.y| <= 1e-5).
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        float4 plane = uniforms.frustumPlanes[planeIndex];
        if (!shadowPass && planeIndex == reversedZNearPlaneIndex) {
            // The exact test restores the original near plane for other materials.
            plane.w = -dot(plane.xyz, uniforms.cameraPositionAndPlanetRadius.xyz);
        }
        if (abs(plane.y) <= 1.0e-5) {
            const float px = (plane.x >= 0.0) ? maximumEastMeters : minimumEastMeters;
            const float pz = (plane.z >= 0.0) ? maximumWorldSouthMeters : minimumWorldSouthMeters;
            if (plane.x * px + plane.z * pz + plane.w < -1.0e-4) {
                return;
            }
        }
    }

    // Fetch 3x3 simulated neighborhood around (eastCell, northCell) for exact shared corner heights,
    // temperatures, and Phong-interpolated slope normals (#108).
    const int e0 = int(eastCell);
    const int n0 = int(northCell);
    const SampledColumnPoint cCenter = sampleColumnPoint(domainIndex, e0, n0, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cEast = sampleColumnPoint(domainIndex, e0 + 1, n0, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cWest = sampleColumnPoint(domainIndex, e0 - 1, n0, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cNorth = sampleColumnPoint(domainIndex, e0, n0 + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cSouth = sampleColumnPoint(domainIndex, e0, n0 - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cSW = sampleColumnPoint(domainIndex, e0 - 1, n0 - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cSE = sampleColumnPoint(domainIndex, e0 + 1, n0 - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cNW = sampleColumnPoint(domainIndex, e0 - 1, n0 + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    const SampledColumnPoint cNE = sampleColumnPoint(domainIndex, e0 + 1, n0 + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);

    // Treat slopes up to ~63 deg as continuous connected mountain terrain; only true sheer cliffs (>2*dx
    // and >2 m) disconnect corners and emit vertical cliff walls (#88, #108).
    const float cliffThresholdMeters = max(2.0, 2.0 * cellSpacingMeters);

    float smoothH_SW, smoothT_SW; float3 smoothN_SW;
    float smoothH_SE, smoothT_SE; float3 smoothN_SE;
    float smoothH_NE, smoothT_NE; float3 smoothN_NE;
    float smoothH_NW, smoothT_NW; float3 smoothN_NW;
    evaluateSharedCorner(cSW, cSouth, cWest, cCenter, cCenter.continuousCurvedHeight, cCenter.temperatureKelvin,
                         cellSpacingMeters, minimumEastMeters, minimumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         smoothH_SW, smoothT_SW, smoothN_SW);
    evaluateSharedCorner(cSouth, cSE, cCenter, cEast, cCenter.continuousCurvedHeight, cCenter.temperatureKelvin,
                         cellSpacingMeters, maximumEastMeters, minimumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         smoothH_SE, smoothT_SE, smoothN_SE);
    evaluateSharedCorner(cCenter, cEast, cNorth, cNE, cCenter.continuousCurvedHeight, cCenter.temperatureKelvin,
                         cellSpacingMeters, maximumEastMeters, maximumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         smoothH_NE, smoothT_NE, smoothN_NE);
    evaluateSharedCorner(cWest, cCenter, cNW, cNorth, cCenter.continuousCurvedHeight, cCenter.temperatureKelvin,
                         cellSpacingMeters, minimumEastMeters, maximumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         smoothH_NW, smoothT_NW, smoothN_NW);

    // Track whether any 2x2 corner on an edge hit the sheer-cliff threshold so disconnected cliff edges
    // ALWAYS emit a sealing vertical wall (eliminating any crack between 2x2 corner test and 1D edge test).
    const bool swCliff = (max(max(cSW.rawElevationOffset, cSouth.rawElevationOffset), max(cWest.rawElevationOffset, cCenter.rawElevationOffset)) -
                          min(min(cSW.rawElevationOffset, cSouth.rawElevationOffset), min(cWest.rawElevationOffset, cCenter.rawElevationOffset))) > cliffThresholdMeters;
    const bool seCliff = (max(max(cSouth.rawElevationOffset, cSE.rawElevationOffset), max(cCenter.rawElevationOffset, cEast.rawElevationOffset)) -
                          min(min(cSouth.rawElevationOffset, cSE.rawElevationOffset), min(cCenter.rawElevationOffset, cEast.rawElevationOffset))) > cliffThresholdMeters;
    const bool neCliff = (max(max(cCenter.rawElevationOffset, cEast.rawElevationOffset), max(cNorth.rawElevationOffset, cNE.rawElevationOffset)) -
                          min(min(cCenter.rawElevationOffset, cEast.rawElevationOffset), min(cNorth.rawElevationOffset, cNE.rawElevationOffset))) > cliffThresholdMeters;
    const bool nwCliff = (max(max(cWest.rawElevationOffset, cCenter.rawElevationOffset), max(cNW.rawElevationOffset, cNorth.rawElevationOffset)) -
                          min(min(cWest.rawElevationOffset, cCenter.rawElevationOffset), min(cNW.rawElevationOffset, cNorth.rawElevationOffset))) > cliffThresholdMeters;

    float cornerH_SW = smoothH_SW;
    float cornerH_SE = smoothH_SE;
    float cornerH_NE = smoothH_NE;
    float cornerH_NW = smoothH_NW;
    float cornerT_SW = smoothT_SW;
    float cornerT_SE = smoothT_SE;
    float cornerT_NE = smoothT_NE;
    float cornerT_NW = smoothT_NW;
    float3 cornerN_SW = smoothN_SW;
    float3 cornerN_SE = smoothN_SE;
    float3 cornerN_NE = smoothN_NE;
    float3 cornerN_NW = smoothN_NW;
    float cellSmoothFactor = 1.0;

    const bool isVoxelDomain = (domainIndex == 0u);
    const bool touchesRigidBlocks = cCenter.usesRigidBlocks || cEast.usesRigidBlocks || cWest.usesRigidBlocks ||
        cNorth.usesRigidBlocks || cSouth.usesRigidBlocks;
    float morphSW = 1.0;
    float morphSE = 1.0;
    float morphNE = 1.0;
    float morphNW = 1.0;
    if (touchesRigidBlocks) {
        morphSW = computeDomain0SmoothMorph(minimumEastMeters, minimumNorthMeters);
        morphSE = computeDomain0SmoothMorph(maximumEastMeters, minimumNorthMeters);
        morphNE = computeDomain0SmoothMorph(maximumEastMeters, maximumNorthMeters);
        morphNW = computeDomain0SmoothMorph(minimumEastMeters, maximumNorthMeters);
    }

    if (cCenter.usesRigidBlocks) {
        cellSmoothFactor = 0.25 * (morphSW + morphSE + morphNE + morphNW);

        cornerH_SW = lerp(cCenter.quantizedCurvedHeight, smoothH_SW, morphSW);
        cornerH_SE = lerp(cCenter.quantizedCurvedHeight, smoothH_SE, morphSE);
        cornerH_NE = lerp(cCenter.quantizedCurvedHeight, smoothH_NE, morphNE);
        cornerH_NW = lerp(cCenter.quantizedCurvedHeight, smoothH_NW, morphNW);
        cornerT_SW = lerp(cCenter.temperatureKelvin, smoothT_SW, morphSW);
        cornerT_SE = lerp(cCenter.temperatureKelvin, smoothT_SE, morphSE);
        cornerT_NE = lerp(cCenter.temperatureKelvin, smoothT_NE, morphNE);
        cornerT_NW = lerp(cCenter.temperatureKelvin, smoothT_NW, morphNW);

        const float3 upNormal = float3(0.0, 1.0, 0.0);
        cornerN_SW = normalize(lerp(upNormal, smoothN_SW, lerp(0.35, 1.0, morphSW)));
        cornerN_SE = normalize(lerp(upNormal, smoothN_SE, lerp(0.35, 1.0, morphSE)));
        cornerN_NE = normalize(lerp(upNormal, smoothN_NE, lerp(0.35, 1.0, morphNE)));
        cornerN_NW = normalize(lerp(upNormal, smoothN_NW, lerp(0.35, 1.0, morphNW)));
    }

    const float cellMaxTopHeight = max(max(cornerH_SW, cornerH_SE), max(cornerH_NE, cornerH_NW));
    const float cellMinTopHeight = min(min(cornerH_SW, cornerH_SE), min(cornerH_NE, cornerH_NW));

    const float centerEastMeters = minimumEastMeters + 0.5 * cellSpacingMeters;
    const float centerNorthMeters = minimumNorthMeters + 0.5 * cellSpacingMeters;

    const float morphSkirtPad = (touchesRigidBlocks && (morphSW + morphSE + morphNE + morphNW) > 0.004) ? 0.08 : 0.0;
    float eastNeighborHeight = (eastCell + 1u < kDomainDimension)
        ? (isVoxelDomain ? (min(cEast.quantizedCurvedHeight, min(cornerH_SE, cornerH_NE)) - morphSkirtPad) : cEast.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);
    float westNeighborHeight = (eastCell > 0u)
        ? (isVoxelDomain ? (min(cWest.quantizedCurvedHeight, min(cornerH_SW, cornerH_NW)) - morphSkirtPad) : cWest.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);
    float northNeighborHeight = (northCell + 1u < kDomainDimension)
        ? (isVoxelDomain ? (min(cNorth.quantizedCurvedHeight, min(cornerH_NE, cornerH_NW)) - morphSkirtPad) : cNorth.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);
    float southNeighborHeight = (northCell > 0u)
        ? (isVoxelDomain ? (min(cSouth.quantizedCurvedHeight, min(cornerH_SW, cornerH_SE)) - morphSkirtPad) : cSouth.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);

    // Keep risers where a rigid block meets an adjoining surface before the common morph completes.
    // Shared corners on continuous media need walls only at sheer cliffs and domain rims.
    bool eastIsSharpCliff = (eastCell + 1u == kDomainDimension) ||
                            ((cCenter.usesRigidBlocks || cEast.usesRigidBlocks) && min(morphSE, morphNE) < 0.999) ||
                            seCliff || neCliff;
    bool westIsSharpCliff = (eastCell == 0u) ||
                            ((cCenter.usesRigidBlocks || cWest.usesRigidBlocks) && min(morphSW, morphNW) < 0.999) ||
                            swCliff || nwCliff;
    bool northIsSharpCliff = (northCell + 1u == kDomainDimension) ||
                             ((cCenter.usesRigidBlocks || cNorth.usesRigidBlocks) && min(morphNW, morphNE) < 0.999) ||
                             neCliff || nwCliff;
    bool southIsSharpCliff = (northCell == 0u) ||
                             ((cCenter.usesRigidBlocks || cSouth.usesRigidBlocks) && min(morphSW, morphSE) < 0.999) ||
                             swCliff || seCliff;

    // Ensure outer rims of finer domains and coarse seam skirts extend cleanly past sloped neighbors
    // even across steep mountain terrain (#88, #108).
    const float seamSkirtMargin = max(0.75, 0.50 * cellSpacingMeters);
    if (domainIndex < 3u) {
        const uint coarseDomain = domainIndex + 1u;
        if (eastCell + 1u == kDomainDimension) {
            eastNeighborHeight = min(
                min(eastNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, maximumEastMeters + 0.5 * cellSpacingMeters, centerNorthMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
        if (eastCell == 0u) {
            westNeighborHeight = min(
                min(westNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, minimumEastMeters - 0.5 * cellSpacingMeters, centerNorthMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
        if (northCell + 1u == kDomainDimension) {
            northNeighborHeight = min(
                min(northNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, centerEastMeters, maximumNorthMeters + 0.5 * cellSpacingMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
        if (northCell == 0u) {
            southNeighborHeight = min(
                min(southNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, centerEastMeters, minimumNorthMeters - 0.5 * cellSpacingMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
    }

    const float3 cameraPosition = uniforms.cameraPositionAndPlanetRadius.xyz;
    const float3 lightDirection = uniforms.shadowLightDirectionAndMode.xyz;
    PieceWallDecisions decisions[4];
    uint emittedQuadCount = 0u;
    float columnMinHeightMeters = cellMinTopHeight;
    const float invSpacing = 1.0 / cellSpacingMeters;

    for (uint pieceIndex = 0u; pieceIndex < pieceCount; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const float pieceMinEast = piece.x;
        const float pieceMinSouth = piece.y;
        const float pieceMaxEast = piece.z;
        const float pieceMaxSouth = piece.w;

        const float u0 = (pieceMinEast == minimumEastMeters) ? 0.0 : clamp((pieceMinEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
        const float u1 = (pieceMaxEast == maximumEastMeters) ? 1.0 : clamp((pieceMaxEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
        // v = 0 at maximumWorldSouthMeters (SW/SE), v = 1 at minimumWorldSouthMeters (NW/NE).
        const float v0 = (pieceMaxSouth == maximumWorldSouthMeters) ? 0.0 : clamp((maximumWorldSouthMeters - pieceMaxSouth) * invSpacing, 0.0, 1.0);
        const float v1 = (pieceMinSouth == minimumWorldSouthMeters) ? 1.0 : clamp((maximumWorldSouthMeters - pieceMinSouth) * invSpacing, 0.0, 1.0);

        const float pSW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, v0);
        const float pSE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, v0);
        const float pNE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, v1);
        const float pNW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, v1);

        PieceWallDecisions d;
        d.emitEast = false;
        d.emitWest = false;
        d.emitNorth = false;
        d.emitSouth = false;
        d.eastBounds = piece;
        d.westBounds = piece;
        d.northBounds = piece;
        d.southBounds = piece;
        d.eastBottom = float2(cellMinTopHeight, cellMinTopHeight);
        d.westBottom = float2(cellMinTopHeight, cellMinTopHeight);
        d.northBottom = float2(cellMinTopHeight, cellMinTopHeight);
        d.southBottom = float2(cellMinTopHeight, cellMinTopHeight);
        d.eastTopSouth = pSE; d.eastTopNorth = pNE;
        d.westTopNorth = pNW; d.westTopSouth = pSW;
        d.northTopEast = pNE; d.northTopWest = pNW;
        d.southTopWest = pSW; d.southTopEast = pSE;

        const float seamMinSouth = max(pieceMinSouth, fineMinWorldSouth);
        const float seamMaxSouth = min(pieceMaxSouth, fineMaxWorldSouth);
        const float seamMinEast = max(pieceMinEast, fineMinEast);
        const float seamMaxEast = min(pieceMaxEast, fineMaxEast);

        // East wall (+X at pieceMaxEast): left=(maxE, maxS)->pSE, right=(maxE, minS)->pNE
        if (shadowPass ? lightDirection.x > 0.0 : cameraPosition.x > pieceMaxEast) {
            const bool onCoarseEdge = (pieceMaxEast >= maximumEastMeters - clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMaxEast - fineMinEast) <= clipEpsilon) && (seamMaxSouth > seamMinSouth + clipEpsilon);
            if (onCoarseEdge && (eastIsSharpCliff || onFineSeam)) {
                float bottom = eastIsSharpCliff ? eastNeighborHeight : 1.0e30;
                if (onFineSeam) {
                    const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 0u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                    bottom = min(bottom, min(min(pSE, pNE), fineRimMin) - seamSkirtMargin);
                }
                float2 bottomCorners = float2(bottom, bottom);
                const float2 wallTop = float2(pSE, pNE);
                if (eastCell + 1u < kDomainDimension && (cCenter.usesRigidBlocks != cEast.usesRigidBlocks)) {
                    bottomCorners = resolveMixedSurfaceWallBottom(
                        cEast, float2(smoothH_SE, smoothH_NE),
                        bool2(seCliff, neCliff), float2(morphSE, morphNE), wallTop
                    );
                }
                if (any(wallTop > bottomCorners + 1.0e-4)) {
                    d.emitEast = true;
                    d.eastBounds = piece;
                    d.eastBottom = bottomCorners;
                }
            } else if (onFineSeam) {
                const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 0u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                const float sv0 = clamp((maximumWorldSouthMeters - seamMaxSouth) * invSpacing, 0.0, 1.0);
                const float sv1 = clamp((maximumWorldSouthMeters - seamMinSouth) * invSpacing, 0.0, 1.0);
                const float topS = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, sv0);
                const float topN = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, sv1);
                const float bottom = min(min(topS, topN), fineRimMin) - seamSkirtMargin;
                if (max(topS, topN) > bottom + 1.0e-4) {
                    d.emitEast = true;
                    d.eastBounds = float4(pieceMinEast, seamMinSouth, pieceMaxEast, seamMaxSouth);
                    d.eastBottom = float2(bottom, bottom);
                    d.eastTopSouth = topS;
                    d.eastTopNorth = topN;
                }
            }
        }

        // West wall (-X at pieceMinEast): left=(minE, minS)->pNW, right=(minE, maxS)->pSW
        if (shadowPass ? lightDirection.x < 0.0 : cameraPosition.x < pieceMinEast) {
            const bool onCoarseEdge = (pieceMinEast <= minimumEastMeters + clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMinEast - fineMaxEast) <= clipEpsilon) && (seamMaxSouth > seamMinSouth + clipEpsilon);
            if (onCoarseEdge && (westIsSharpCliff || onFineSeam)) {
                float bottom = westIsSharpCliff ? westNeighborHeight : 1.0e30;
                if (onFineSeam) {
                    const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 511u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                    bottom = min(bottom, min(min(pNW, pSW), fineRimMin) - seamSkirtMargin);
                }
                float2 bottomCorners = float2(bottom, bottom);
                const float2 wallTop = float2(pNW, pSW);
                if (eastCell > 0u && (cCenter.usesRigidBlocks != cWest.usesRigidBlocks)) {
                    bottomCorners = resolveMixedSurfaceWallBottom(
                        cWest, float2(smoothH_NW, smoothH_SW),
                        bool2(nwCliff, swCliff), float2(morphNW, morphSW), wallTop
                    );
                }
                if (any(wallTop > bottomCorners + 1.0e-4)) {
                    d.emitWest = true;
                    d.westBounds = piece;
                    d.westBottom = bottomCorners;
                }
            } else if (onFineSeam) {
                const float fineRimMin = sampleFineEastWestRimMinHeight(fineDomain, 511u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                const float sv0 = clamp((maximumWorldSouthMeters - seamMaxSouth) * invSpacing, 0.0, 1.0);
                const float sv1 = clamp((maximumWorldSouthMeters - seamMinSouth) * invSpacing, 0.0, 1.0);
                const float topS = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, sv0);
                const float topN = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, sv1);
                const float bottom = min(min(topN, topS), fineRimMin) - seamSkirtMargin;
                if (max(topN, topS) > bottom + 1.0e-4) {
                    d.emitWest = true;
                    d.westBounds = float4(pieceMinEast, seamMinSouth, pieceMaxEast, seamMaxSouth);
                    d.westBottom = float2(bottom, bottom);
                    d.westTopNorth = topN;
                    d.westTopSouth = topS;
                }
            }
        }

        // North wall (-Z at pieceMinSouth): left=(maxE, minS)->pNE, right=(minE, minS)->pNW
        if (shadowPass ? lightDirection.z < 0.0 : cameraPosition.z < pieceMinSouth) {
            const bool onCoarseEdge = (pieceMinSouth <= minimumWorldSouthMeters + clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMinSouth - fineMaxWorldSouth) <= clipEpsilon) && (seamMaxEast > seamMinEast + clipEpsilon);
            if (onCoarseEdge && (northIsSharpCliff || onFineSeam)) {
                float bottom = northIsSharpCliff ? northNeighborHeight : 1.0e30;
                if (onFineSeam) {
                    const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 0u, seamMinEast, seamMaxEast, planetRadiusMeters);
                    bottom = min(bottom, min(min(pNE, pNW), fineRimMin) - seamSkirtMargin);
                }
                float2 bottomCorners = float2(bottom, bottom);
                const float2 wallTop = float2(pNE, pNW);
                if (northCell + 1u < kDomainDimension && (cCenter.usesRigidBlocks != cNorth.usesRigidBlocks)) {
                    bottomCorners = resolveMixedSurfaceWallBottom(
                        cNorth, float2(smoothH_NE, smoothH_NW),
                        bool2(neCliff, nwCliff), float2(morphNE, morphNW), wallTop
                    );
                }
                if (any(wallTop > bottomCorners + 1.0e-4)) {
                    d.emitNorth = true;
                    d.northBounds = piece;
                    d.northBottom = bottomCorners;
                }
            } else if (onFineSeam) {
                const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 0u, seamMinEast, seamMaxEast, planetRadiusMeters);
                const float su0 = clamp((seamMinEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
                const float su1 = clamp((seamMaxEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
                const float topW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su0, v1);
                const float topE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su1, v1);
                const float bottom = min(min(topE, topW), fineRimMin) - seamSkirtMargin;
                if (max(topE, topW) > bottom + 1.0e-4) {
                    d.emitNorth = true;
                    d.northBounds = float4(seamMinEast, pieceMinSouth, seamMaxEast, pieceMaxSouth);
                    d.northBottom = float2(bottom, bottom);
                    d.northTopEast = topE;
                    d.northTopWest = topW;
                }
            }
        }

        // South wall (+Z at pieceMaxSouth): left=(minE, maxS)->pSW, right=(maxE, maxS)->pSE
        if (shadowPass ? lightDirection.z > 0.0 : cameraPosition.z > pieceMaxSouth) {
            const bool onCoarseEdge = (pieceMaxSouth >= maximumWorldSouthMeters - clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMaxSouth - fineMinWorldSouth) <= clipEpsilon) && (seamMaxEast > seamMinEast + clipEpsilon);
            if (onCoarseEdge && (southIsSharpCliff || onFineSeam)) {
                float bottom = southIsSharpCliff ? southNeighborHeight : 1.0e30;
                if (onFineSeam) {
                    const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 511u, seamMinEast, seamMaxEast, planetRadiusMeters);
                    bottom = min(bottom, min(min(pSW, pSE), fineRimMin) - seamSkirtMargin);
                }
                float2 bottomCorners = float2(bottom, bottom);
                const float2 wallTop = float2(pSW, pSE);
                if (northCell > 0u && (cCenter.usesRigidBlocks != cSouth.usesRigidBlocks)) {
                    bottomCorners = resolveMixedSurfaceWallBottom(
                        cSouth, float2(smoothH_SW, smoothH_SE),
                        bool2(swCliff, seCliff), float2(morphSW, morphSE), wallTop
                    );
                }
                if (any(wallTop > bottomCorners + 1.0e-4)) {
                    d.emitSouth = true;
                    d.southBounds = piece;
                    d.southBottom = bottomCorners;
                }
            } else if (onFineSeam) {
                const float fineRimMin = sampleFineNorthSouthRimMinHeight(fineDomain, 511u, seamMinEast, seamMaxEast, planetRadiusMeters);
                const float su0 = clamp((seamMinEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
                const float su1 = clamp((seamMaxEast - minimumEastMeters) * invSpacing, 0.0, 1.0);
                const float topW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su0, v0);
                const float topE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, su1, v0);
                const float bottom = min(min(topW, topE), fineRimMin) - seamSkirtMargin;
                if (max(topW, topE) > bottom + 1.0e-4) {
                    d.emitSouth = true;
                    d.southBounds = float4(seamMinEast, pieceMinSouth, seamMaxEast, pieceMaxSouth);
                    d.southBottom = float2(bottom, bottom);
                    d.southTopWest = topW;
                    d.southTopEast = topE;
                }
            }
        }

        decisions[pieceIndex] = d;
        emittedQuadCount += 1u;
        if (d.emitEast) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(d.eastBottom.x, d.eastBottom.y));
        }
        if (d.emitWest) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(d.westBottom.x, d.westBottom.y));
        }
        if (d.emitNorth) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(d.northBottom.x, d.northBottom.y));
        }
        if (d.emitSouth) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, min(d.southBottom.x, d.southBottom.y));
        }
    }

    // Stage 2 exact 3D AABB frustum test enclosing the quad corners and every emitted vertical riser.
    const float3 columnAabbMin = float3(minimumEastMeters, columnMinHeightMeters, minimumWorldSouthMeters);
    const float3 columnAabbMax = float3(maximumEastMeters, cellMaxTopHeight, maximumWorldSouthMeters);
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        float4 plane = uniforms.frustumPlanes[planeIndex];
        if (!shadowPass && planeIndex == reversedZNearPlaneIndex &&
            uint(cCenter.gpuMaterialIndex + 0.5) == kWaterMaterialIndex) {
            // Keep the water interface inside the standard near plane. The local color projection
            // gives these fragments their own depth so closer water can occlude farther faces.
            plane.w = -dot(plane.xyz, uniforms.cameraPositionAndPlanetRadius.xyz);
        }
        const float3 positiveCorner = float3(
            (plane.x >= 0.0) ? columnAabbMax.x : columnAabbMin.x,
            (plane.y >= 0.0) ? columnAabbMax.y : columnAabbMin.y,
            (plane.z >= 0.0) ? columnAabbMax.z : columnAabbMin.z
        );
        if (dot(plane.xyz, positiveCorner) + plane.w < -1.0e-4) {
            return;
        }
    }

    // With at most four pieces and five faces per cell, four 512² domains request at most 20,971,520 quads.
    uint writeQuadIndex = 0u;
    InterlockedAdd(indirectDrawCommandWords[requestedSurfaceQuadCountWord], emittedQuadCount, writeQuadIndex);
    const uint writeQuadLimit = min(writeQuadIndex + emittedQuadCount, uniforms.maximumQuadCapacity);
    if (writeQuadIndex >= writeQuadLimit) {
        return;
    }

    const uint materialIndex = min(uint(cCenter.gpuMaterialIndex + 0.5), 127u);
    const float raisedNeighborCount =
        ((eastCell + 1u < kDomainDimension && cEast.quantizedOffset > cCenter.quantizedOffset + 0.002) ? 1.0 : 0.0) +
        ((eastCell > 0u && cWest.quantizedOffset > cCenter.quantizedOffset + 0.002) ? 1.0 : 0.0) +
        ((northCell + 1u < kDomainDimension && cNorth.quantizedOffset > cCenter.quantizedOffset + 0.002) ? 1.0 : 0.0) +
        ((northCell > 0u && cSouth.quantizedOffset > cCenter.quantizedOffset + 0.002) ? 1.0 : 0.0);
    // Apply voxel step ambient occlusion inside D0's crisp voxel core, and transition smoothly into
    // heightfield concavity / valley sky-accessibility AO on Distant Horizons smooth terrain (#108).
    const float voxelAo = 1.0 - 0.08 * raisedNeighborCount;
    const float neighborMeanElevation = 0.125 * (
        cEast.rawElevationOffset + cWest.rawElevationOffset +
        cNorth.rawElevationOffset + cSouth.rawElevationOffset +
        cSW.rawElevationOffset + cSE.rawElevationOffset +
        cNW.rawElevationOffset + cNE.rawElevationOffset
    );
    const float valleyConcavity = max(neighborMeanElevation - cCenter.rawElevationOffset, 0.0) / max(cellSpacingMeters, 0.125);
    const float smoothValleyAo = clamp(1.0 - valleyConcavity * 0.55, 0.72, 1.0);
    const float topAo = lerp(voxelAo, smoothValleyAo, cellSmoothFactor);
    const uint topFaceSlot = (cellSmoothFactor >= 0.99) ? 5u : 0u;

    for (uint pieceIndex = 0u; pieceIndex < pieceCount && writeQuadIndex < writeQuadLimit; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const PieceWallDecisions d = decisions[pieceIndex];

        const float u0 = (piece.x == minimumEastMeters) ? 0.0 : clamp((piece.x - minimumEastMeters) * invSpacing, 0.0, 1.0);
        const float u1 = (piece.z == maximumEastMeters) ? 1.0 : clamp((piece.z - minimumEastMeters) * invSpacing, 0.0, 1.0);
        const float v0 = (piece.w == maximumWorldSouthMeters) ? 0.0 : clamp((maximumWorldSouthMeters - piece.w) * invSpacing, 0.0, 1.0);
        const float v1 = (piece.y == minimumWorldSouthMeters) ? 1.0 : clamp((maximumWorldSouthMeters - piece.y) * invSpacing, 0.0, 1.0);

        const float pH_SW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, v0);
        const float pH_SE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, v0);
        const float pH_NE = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u1, v1);
        const float pH_NW = bilerpQuad(cornerH_SW, cornerH_SE, cornerH_NE, cornerH_NW, u0, v1);

        const float pT_SW = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u0, v0);
        const float pT_SE = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u1, v0);
        const float pT_NE = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u1, v1);
        const float pT_NW = bilerpQuad(cornerT_SW, cornerT_SE, cornerT_NE, cornerT_NW, u0, v1);

        const float3 pN_SW = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u0), lerp(cornerN_NW, cornerN_NE, u0), v0));
        const float3 pN_SE = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u1), lerp(cornerN_NW, cornerN_NE, u1), v0));
        const float3 pN_NE = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u1), lerp(cornerN_NW, cornerN_NE, u1), v1));
        const float3 pN_NW = normalize(lerp(lerp(cornerN_SW, cornerN_SE, u0), lerp(cornerN_NW, cornerN_NE, u0), v1));

        SurfaceRenderQuad topQuad;
        topQuad.boundsAndExtents = piece;
        topQuad.cornerHeights = float4(pH_SW, pH_SE, pH_NE, pH_NW);
        topQuad.cornerTemperatures = float4(pT_SW, pT_SE, pT_NE, pT_NW);
        topQuad.normalsAndMeta = uint4(
            packTwoNormals32(pN_SW, pN_SE),
            packTwoNormals32(pN_NE, pN_NW),
            asuint(cellSmoothFactor),
            packFaceMaterialOcclusion(materialIndex, topFaceSlot, topAo)
        );
        visibleQuads[writeQuadIndex++] = topQuad;

        const float4 riserTemps = float4(
            cCenter.temperatureKelvin, cCenter.temperatureKelvin, cCenter.temperatureKelvin, cCenter.temperatureKelvin
        );
        const float3 smoothSkirtNormal = normalize(pN_SW + pN_SE + pN_NE + pN_NW);
        const uint packedSkirtNormal = packTwoNormals32(smoothSkirtNormal, smoothSkirtNormal);
        // Use smooth slope normal on D1..D3 seam skirts AND on D0's outer morph ring (cellSmoothFactor > 0.25)
        // so morphed rolling hillsides blend seamlessly into D1 without dark vertical voxel speckles.
        const bool smoothTerrainCell = (cellSmoothFactor >= 0.25);
        if (d.emitEast && writeQuadIndex < writeQuadLimit) {
            const uint isSmoothSkirt = (smoothTerrainCell && !(seCliff || neCliff)) ? 1u : 0u;
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.eastBounds;
            sideQuad.cornerHeights = float4(d.eastBottom, d.eastTopNorth, d.eastTopSouth);
            sideQuad.cornerTemperatures = riserTemps;
            sideQuad.normalsAndMeta = uint4(
                isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
                isSmoothSkirt,
                asuint(cellSmoothFactor),
                packFaceMaterialOcclusion(materialIndex, 1u, isSmoothSkirt != 0u ? 1.0 : 0.94)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (d.emitWest && writeQuadIndex < writeQuadLimit) {
            const uint isSmoothSkirt = (smoothTerrainCell && !(swCliff || nwCliff)) ? 1u : 0u;
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.westBounds;
            sideQuad.cornerHeights = float4(d.westBottom, d.westTopSouth, d.westTopNorth);
            sideQuad.cornerTemperatures = riserTemps;
            sideQuad.normalsAndMeta = uint4(
                isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
                isSmoothSkirt,
                asuint(cellSmoothFactor),
                packFaceMaterialOcclusion(materialIndex, 2u, isSmoothSkirt != 0u ? 1.0 : 0.92)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (d.emitNorth && writeQuadIndex < writeQuadLimit) {
            const uint isSmoothSkirt = (smoothTerrainCell && !(neCliff || nwCliff)) ? 1u : 0u;
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.northBounds;
            sideQuad.cornerHeights = float4(d.northBottom, d.northTopWest, d.northTopEast);
            sideQuad.cornerTemperatures = riserTemps;
            sideQuad.normalsAndMeta = uint4(
                isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
                isSmoothSkirt,
                asuint(cellSmoothFactor),
                packFaceMaterialOcclusion(materialIndex, 3u, isSmoothSkirt != 0u ? 1.0 : 0.93)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (d.emitSouth && writeQuadIndex < writeQuadLimit) {
            const uint isSmoothSkirt = (smoothTerrainCell && !(swCliff || seCliff)) ? 1u : 0u;
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.southBounds;
            sideQuad.cornerHeights = float4(d.southBottom, d.southTopEast, d.southTopWest);
            sideQuad.cornerTemperatures = riserTemps;
            sideQuad.normalsAndMeta = uint4(
                isSmoothSkirt != 0u ? packedSkirtNormal : 0u,
                isSmoothSkirt,
                asuint(cellSmoothFactor),
                packFaceMaterialOcclusion(materialIndex, 4u, isSmoothSkirt != 0u ? 1.0 : 0.95)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
    }
}
