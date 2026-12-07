// Cohesive GPU crosshair raymarch (with exact D1..D3 smooth bilinear heightfield & live Delaunay D3
// outer-collar morph matching SurfaceEmitVisibleQuads #108), density-coupled fluid buoyancy state, and
// exact D0-complete 32x32 fine (+/-2 m) + 32x32 coarse max-pooled (+/-16 m) solid + free-surface wave
// collision patch probe (#110, #127) (767 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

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

struct SurfaceProbeResult {
    float4 hitCoordinatesAndHeight;
    float4 depthTemperatureVelocity;
    float4 ratesFootAndDomain;
    float4 summaryRanges;
    float4 footNeighborHeights;           // x = +E, y = -E, z = +N, w = -N at capsule radius 0.32 m (#110)
    float4 footPhysicsState;              // x = solidFraction, y = flowVelE, z = flowVelN, w = gpuMaterialIndex
    float4 footFluidAndPatchOrigin;       // x = mobileFluidDepthMeters, y = patchCenterEast, z = patchCenterNorth, w = patchValidFlag
    float4 footSurfaceDynamics;           // x = footSurfaceRateMetersPerSecond, y = footTemperatureKelvin, z = footCenterSurfaceHeightMeters, w = 0
    float4 localSolidHeightPatch[256];    // 32x32 fine D0 solid-obstacle curved heights (+/-2.0 m at 0.125 m spacing)
    float4 coarseSolidHeightPatch[256];   // 32x32 coarse max-pooled solid-obstacle heights (+/-16.0 m at 1.0 m spacing)
    float4 localSurfaceHeightPatch[256];  // 32x32 fine D0 free-surface curved heights (+/-2.0 m at 0.125 m spacing, #127)
    float4 coarseSurfaceHeightPatch[256]; // 32x32 coarse max-pooled free-surface heights (+/-16.0 m at 1.0 m spacing, #127)
};

struct ProbeUniforms {
    float4 rayOriginMeters;
    float4 rayDirectionUnit;
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 playerPositionAndPadding; // x = playerE, y = playerN, z = planetRefFluidDepth, w = asfloat(horizonSeamTriangleCount)
    float4 domainRemainderEastMeters;
    float4 domainRemainderNorthMeters;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<ProbeUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t2, space0);
RWStructuredBuffer<SurfaceProbeResult> probeOutput : register(u0, space1);
#else
ConstantBuffer<ProbeUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles;
StructuredBuffer<PlanetCellState> planetCellStates;
RWStructuredBuffer<SurfaceProbeResult> probeOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const float kPatchSpacingMeters = 0.125;
static const float kCoarsePatchSpacingMeters = 1.0;

float computeCurvatureDropMeters(float eastMeters, float northMeters, float planetRadiusMeters) {
    const float d2 = eastMeters * eastMeters + northMeters * northMeters;
    return (d2 / (2.0 * planetRadiusMeters)) *
           (1.0 - d2 / (12.0 * planetRadiusMeters * planetRadiusMeters));
}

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
    const float sinc = (theta > 1.0e-4) ? (sin(theta) / theta) : (1.0 - (theta * theta) * (1.0 / 6.0));
    const float halfSin = sin(0.5 * theta);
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

    const PlanetCellState s0 = planetCellStates[asuint(matched.dualBasis0AndCell0Bits.w)];
    const PlanetCellState s1 = planetCellStates[asuint(matched.dualBasis1AndCell1Bits.w)];
    const PlanetCellState s2 = planetCellStates[asuint(matched.dualBasis2AndCell2Bits.w)];
    const float e0 = s0.substrateAndMaterial.x + max(s0.depthAndMomentum.x, 1.0e-3) - planetRefDepthMeters;
    const float e1 = s1.substrateAndMaterial.x + max(s1.depthAndMomentum.x, 1.0e-3) - planetRefDepthMeters;
    const float e2 = s2.substrateAndMaterial.x + max(s2.depthAndMomentum.x, 1.0e-3) - planetRefDepthMeters;
    return (cw0 * e0 + cw1 * e1 + cw2 * e2) * invSum;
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

// Evaluates a single cell's authoritative free-surface elevation offset (including exact D3 live Delaunay
// outer-collar morph matching SurfaceEmitVisibleQuads.comp.slang #108).
float evaluateCellRawElevationOffset(
    uint domainIndex,
    int eastCell,
    int northCell,
    out SurfaceCellState outState
) {
    const uint ce = uint(clamp(eastCell, 0, 511));
    const uint cn = uint(clamp(northCell, 0, 511));
    const uint flatIndex = domainIndex * kCellsPerDomain + cn * kDomainDimension + ce;
    outState = surfaceStates[flatIndex];

    const float planetRefDepth = uniforms.playerPositionAndPadding.z;
    const float planetaryFluidOffsetMeters =
        (outState.precisionAndThermodynamics.w > 0.0 && planetRefDepth > 0.0)
            ? (outState.precisionAndThermodynamics.w - planetRefDepth)
            : 0.0;
    float rawElevationOffset =
        outState.substrateAndMaterial.x + planetaryFluidOffsetMeters +
        (max(outState.depthMomentumTemperature.x, 1.0e-3) - uniforms.domainReferenceDepthsMeters[domainIndex]);

    const uint seamTriCount = asuint(uniforms.playerPositionAndPadding.w);
    if (domainIndex == 3u && seamTriCount > 0u) {
        const float spacing = uniforms.domainSpacingsMeters[3];
        const float halfSpan = 256.0 * spacing;
        const float domainLocalEast = (float(ce) + 0.5) * spacing - halfSpan;
        const float domainLocalNorth = (float(cn) + 0.5) * spacing - halfSpan;
        const float domainEdgeRadius = max(abs(domainLocalEast), abs(domainLocalNorth));
        if (domainEdgeRadius > 11500.0) {
            const float morphU = clamp((domainEdgeRadius - 11500.0) / (16256.0 - 11500.0), 0.0, 1.0);
            const float smoothMorph = morphU * morphU * (3.0 - 2.0 * morphU);
            const float centerEast = domainLocalEast - uniforms.domainRemainderEastMeters[3];
            const float centerNorth = domainLocalNorth - uniforms.domainRemainderNorthMeters[3];
            const float planetElev = evaluateLivePlanetDelaunayElevationMeters(
                centerEast,
                centerNorth,
                uniforms.rayOriginMeters.w,
                planetRefDepth,
                seamTriCount
            );
            rawElevationOffset = lerp(rawElevationOffset, planetElev, smoothMorph);
        }
    }
    return rawElevationOffset;
}

float evaluateCurvedSurfaceHeightWithOffset(
    float eastMeters,
    float northMeters,
    out SurfaceCellState sampledState,
    out uint sampledDomain,
    out float outRawElevationOffset
) {
    sampledDomain = selectDomainForOffset(eastMeters, northMeters);
    const float spacing = uniforms.domainSpacingsMeters[sampledDomain];
    const float halfSpan = 256.0 * spacing;
    const float shiftedEast = eastMeters + uniforms.domainRemainderEastMeters[sampledDomain];
    const float shiftedNorth = northMeters + uniforms.domainRemainderNorthMeters[sampledDomain];
    const float cellCoordE = (shiftedEast + halfSpan) / spacing;
    const float cellCoordN = (shiftedNorth + halfSpan) / spacing;
    const int nearestE = clamp(int(floor(cellCoordE)), 0, 511);
    const int nearestN = clamp(int(floor(cellCoordN)), 0, 511);

    float rawElevationOffset = evaluateCellRawElevationOffset(sampledDomain, nearestE, nearestN, sampledState);

    // On continuous Distant Horizons domains (D1..D3), match the renderer's smooth shared-corner bilinear surface
    // heightfield so crosshair rays hit the exact visible terrain even across D3's outer morph collar (#108).
    if (sampledDomain >= 1u) {
        const float fE = cellCoordE - 0.5;
        const float fN = cellCoordN - 0.5;
        const int e0 = clamp(int(floor(fE)), 0, 511);
        const int n0 = clamp(int(floor(fN)), 0, 511);
        const int e1 = min(e0 + 1, 511);
        const int n1 = min(n0 + 1, 511);
        const float tx = clamp(fE - float(e0), 0.0, 1.0);
        const float ty = clamp(fN - float(n0), 0.0, 1.0);
        SurfaceCellState s00, s10, s01, s11;
        const float h00 = evaluateCellRawElevationOffset(sampledDomain, e0, n0, s00);
        const float h10 = evaluateCellRawElevationOffset(sampledDomain, e1, n0, s10);
        const float h01 = evaluateCellRawElevationOffset(sampledDomain, e0, n1, s01);
        const float h11 = evaluateCellRawElevationOffset(sampledDomain, e1, n1, s11);
        const float hMin = min(min(h00, h10), min(h01, h11));
        const float hMax = max(max(h00, h10), max(h01, h11));
        const float cliffThreshold = max(2.0, 2.0 * spacing);
        if ((hMax - hMin) <= cliffThreshold) {
            rawElevationOffset = lerp(lerp(h00, h10, tx), lerp(h01, h11, tx), ty);
        }
    }

    outRawElevationOffset = rawElevationOffset;
    return rawElevationOffset - computeCurvatureDropMeters(eastMeters, northMeters, uniforms.rayOriginMeters.w);
}

float evaluateCurvedSurfaceHeight(float eastMeters, float northMeters, out SurfaceCellState sampledState, out uint sampledDomain) {
    float rawElev = 0.0;
    return evaluateCurvedSurfaceHeightWithOffset(eastMeters, northMeters, sampledState, sampledDomain, rawElev);
}

void evaluateCurvedObstacleAndSurfaceHeights(
    float eastMeters,
    float northMeters,
    out float outSolidHeightMeters,
    out float outSurfaceHeightMeters
) {
    // Fast path for D0 (+/-32 m), which covers >99.9% of fine (+/-2 m) collision patch queries without
    // domain selection loops or D1..D3 bilinear/seam checks (#127 Pass 2).
    const float domain0Spacing = uniforms.domainSpacingsMeters[0];
    const float domain0HalfSpan = 256.0 * domain0Spacing;
    const float shiftedEast = eastMeters + uniforms.domainRemainderEastMeters[0];
    const float shiftedNorth = northMeters + uniforms.domainRemainderNorthMeters[0];
    if (abs(shiftedEast) < domain0HalfSpan && abs(shiftedNorth) < domain0HalfSpan) {
        const uint eastCell = uint(clamp(int(floor((shiftedEast + domain0HalfSpan) / domain0Spacing)), 0, 511));
        const uint northCell = uint(clamp(int(floor((shiftedNorth + domain0HalfSpan) / domain0Spacing)), 0, 511));
        const SurfaceCellState cellState = surfaceStates[northCell * kDomainDimension + eastCell];
        const float planetReferenceDepth = uniforms.playerPositionAndPadding.z;
        const float planetaryFluidOffsetMeters =
            (cellState.precisionAndThermodynamics.w > 0.0 && planetReferenceDepth > 0.0)
                ? (cellState.precisionAndThermodynamics.w - planetReferenceDepth)
                : 0.0;
        const float rawElevationOffset =
            cellState.substrateAndMaterial.x + planetaryFluidOffsetMeters +
            (max(cellState.depthMomentumTemperature.x, 1.0e-3) - uniforms.domainReferenceDepthsMeters[0]);
        outSurfaceHeightMeters =
            rawElevationOffset - computeCurvatureDropMeters(eastMeters, northMeters, uniforms.rayOriginMeters.w);
        const float mobileLiquidFraction = computeMobileLiquidFraction(cellState.enthalpyAndRates.w);
        outSolidHeightMeters = outSurfaceHeightMeters - max(cellState.depthMomentumTemperature.x, 0.0) * mobileLiquidFraction;
        return;
    }

    SurfaceCellState cellState;
    uint sampledDomain = 0u;
    outSurfaceHeightMeters = evaluateCurvedSurfaceHeight(eastMeters, northMeters, cellState, sampledDomain);
    const float mobileLiquidFraction = computeMobileLiquidFraction(cellState.enthalpyAndRates.w);
    outSolidHeightMeters = outSurfaceHeightMeters - max(cellState.depthMomentumTemperature.x, 0.0) * mobileLiquidFraction;
}

// Exact conservative max-pool over EVERY D0 (0.125 m) and D1 (1.0 m) cell intersecting the 1.0 m x 1.0 m
// coarse collision cell so both single-voxel solid cliffs (#110) and dynamic liquid wave crests (#127)
// are captured in a single hoisted cell-state fetch pass (curvature drop varies by < 1.3 um across a 1 m
// cell inside +/-16 m and is hoisted outside the inner loop, #127 Pass 2).
void evaluateCoarseMaxObstacleAndSurfaceHeights(
    float cellMinimumEastMeters,
    float cellMinimumNorthMeters,
    out float outMaximumSolidHeightMeters,
    out float outMaximumSurfaceHeightMeters
) {
    float maximumRawSolidOffsetMeters = -1.0e9;
    float maximumRawSurfaceOffsetMeters = -1.0e9;
    const float cellMaximumEastMeters = cellMinimumEastMeters + kCoarsePatchSpacingMeters;
    const float cellMaximumNorthMeters = cellMinimumNorthMeters + kCoarsePatchSpacingMeters;
    const float cellCenterEastMeters = cellMinimumEastMeters + 0.5 * kCoarsePatchSpacingMeters;
    const float cellCenterNorthMeters = cellMinimumNorthMeters + 0.5 * kCoarsePatchSpacingMeters;
    const float coarseCellCurvatureDropMeters =
        computeCurvatureDropMeters(cellCenterEastMeters, cellCenterNorthMeters, uniforms.rayOriginMeters.w);
    const float planetReferenceDepth = uniforms.playerPositionAndPadding.z;
    const bool hasPlanetReferenceDepth = (planetReferenceDepth > 0.0);

    const float domain0Spacing = uniforms.domainSpacingsMeters[0];
    const float domain0HalfSpan = 256.0 * domain0Spacing;
    const float domain0MinimumShiftedEast = cellMinimumEastMeters + uniforms.domainRemainderEastMeters[0];
    const float domain0MaximumShiftedEast = cellMaximumEastMeters + uniforms.domainRemainderEastMeters[0];
    const float domain0MinimumShiftedNorth = cellMinimumNorthMeters + uniforms.domainRemainderNorthMeters[0];
    const float domain0MaximumShiftedNorth = cellMaximumNorthMeters + uniforms.domainRemainderNorthMeters[0];

    const bool overlapsDomain0 =
        (domain0MaximumShiftedEast > -domain0HalfSpan) && (domain0MinimumShiftedEast < domain0HalfSpan) &&
        (domain0MaximumShiftedNorth > -domain0HalfSpan) && (domain0MinimumShiftedNorth < domain0HalfSpan);
    const bool fullyInsideDomain0 =
        (domain0MinimumShiftedEast >= -domain0HalfSpan) && (domain0MaximumShiftedEast <= domain0HalfSpan) &&
        (domain0MinimumShiftedNorth >= -domain0HalfSpan) && (domain0MaximumShiftedNorth <= domain0HalfSpan);

    if (overlapsDomain0) {
        const float domain0ReferenceDepth = uniforms.domainReferenceDepthsMeters[0];
        const int eastBegin = clamp(int(floor((domain0MinimumShiftedEast + domain0HalfSpan) / domain0Spacing)), 0, 511);
        const int eastEnd = clamp(int(floor((domain0MaximumShiftedEast + domain0HalfSpan - 1.0e-5) / domain0Spacing)), 0, 511);
        const int northBegin = clamp(int(floor((domain0MinimumShiftedNorth + domain0HalfSpan) / domain0Spacing)), 0, 511);
        const int northEnd = clamp(int(floor((domain0MaximumShiftedNorth + domain0HalfSpan - 1.0e-5) / domain0Spacing)), 0, 511);
        for (int northCell = northBegin; northCell <= northEnd; ++northCell) {
            const uint rowBase = uint(northCell) * kDomainDimension;
            for (int eastCell = eastBegin; eastCell <= eastEnd; ++eastCell) {
                const SurfaceCellState cellState = surfaceStates[rowBase + uint(eastCell)];
                const float planetaryFluidOffsetMeters =
                    (hasPlanetReferenceDepth && cellState.precisionAndThermodynamics.w > 0.0)
                        ? (cellState.precisionAndThermodynamics.w - planetReferenceDepth)
                        : 0.0;
                const float cellDepthMeters = max(cellState.depthMomentumTemperature.x, 1.0e-3);
                const float rawSurfaceOffsetMeters =
                    cellState.substrateAndMaterial.x + planetaryFluidOffsetMeters +
                    (cellDepthMeters - domain0ReferenceDepth);
                const float mobileLiquidFraction = computeMobileLiquidFraction(cellState.enthalpyAndRates.w);
                const float rawSolidOffsetMeters =
                    rawSurfaceOffsetMeters - max(cellState.depthMomentumTemperature.x, 0.0) * mobileLiquidFraction;
                maximumRawSurfaceOffsetMeters = max(maximumRawSurfaceOffsetMeters, rawSurfaceOffsetMeters);
                maximumRawSolidOffsetMeters = max(maximumRawSolidOffsetMeters, rawSolidOffsetMeters);
            }
        }
    }

    if (!fullyInsideDomain0) {
        const float domain1Spacing = uniforms.domainSpacingsMeters[1];
        const float domain1HalfSpan = 256.0 * domain1Spacing;
        const float domain1ReferenceDepth = uniforms.domainReferenceDepthsMeters[1];
        const float domain1MinimumShiftedEast = cellMinimumEastMeters + uniforms.domainRemainderEastMeters[1];
        const float domain1MaximumShiftedEast = cellMaximumEastMeters + uniforms.domainRemainderEastMeters[1];
        const float domain1MinimumShiftedNorth = cellMinimumNorthMeters + uniforms.domainRemainderNorthMeters[1];
        const float domain1MaximumShiftedNorth = cellMaximumNorthMeters + uniforms.domainRemainderNorthMeters[1];
        const int eastBegin = clamp(int(floor((domain1MinimumShiftedEast + domain1HalfSpan) / domain1Spacing)), 0, 511);
        const int eastEnd = clamp(int(floor((domain1MaximumShiftedEast + domain1HalfSpan - 1.0e-5) / domain1Spacing)), 0, 511);
        const int northBegin = clamp(int(floor((domain1MinimumShiftedNorth + domain1HalfSpan) / domain1Spacing)), 0, 511);
        const int northEnd = clamp(int(floor((domain1MaximumShiftedNorth + domain1HalfSpan - 1.0e-5) / domain1Spacing)), 0, 511);
        for (int northCell = northBegin; northCell <= northEnd; ++northCell) {
            const uint rowBase = kCellsPerDomain + uint(northCell) * kDomainDimension;
            for (int eastCell = eastBegin; eastCell <= eastEnd; ++eastCell) {
                const SurfaceCellState cellState = surfaceStates[rowBase + uint(eastCell)];
                const float planetaryFluidOffsetMeters =
                    (hasPlanetReferenceDepth && cellState.precisionAndThermodynamics.w > 0.0)
                        ? (cellState.precisionAndThermodynamics.w - planetReferenceDepth)
                        : 0.0;
                const float cellDepthMeters = max(cellState.depthMomentumTemperature.x, 1.0e-3);
                const float rawSurfaceOffsetMeters =
                    cellState.substrateAndMaterial.x + planetaryFluidOffsetMeters +
                    (cellDepthMeters - domain1ReferenceDepth);
                const float mobileLiquidFraction = computeMobileLiquidFraction(cellState.enthalpyAndRates.w);
                const float rawSolidOffsetMeters =
                    rawSurfaceOffsetMeters - max(cellState.depthMomentumTemperature.x, 0.0) * mobileLiquidFraction;
                maximumRawSurfaceOffsetMeters = max(maximumRawSurfaceOffsetMeters, rawSurfaceOffsetMeters);
                maximumRawSolidOffsetMeters = max(maximumRawSolidOffsetMeters, rawSolidOffsetMeters);
            }
        }
    }
    outMaximumSolidHeightMeters = maximumRawSolidOffsetMeters - coarseCellCurvatureDropMeters;
    outMaximumSurfaceHeightMeters = maximumRawSurfaceOffsetMeters - coarseCellCurvatureDropMeters;
}

// Dispatched as (1, 4, 1) with [numthreads(8, 8, 1)] = 8x32 = 256 threads:
// - All 256 threads populate fine (+/-2.0 m, 0.125 m) and coarse (+/-16.0 m, 1.0 m exact max-pooled)
//   solid-obstacle and free-surface wave height patches in a single shared cell-read pass (#110, #127).
// - Thread (0, 0) also executes the crosshair raymarch and capsule foot physics header.
[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint tx = dispatchThreadIdentifier.x;
    const uint ty = dispatchThreadIdentifier.y;
    if (tx >= 8u || ty >= 32u) {
        return;
    }

    const float px = uniforms.playerPositionAndPadding.x;
    const float pn = uniforms.playerPositionAndPadding.y;

    const float cellNorth = pn + (float(ty) - 15.5) * kPatchSpacingMeters;
    const uint baseEast = tx * 4u;
    float fineSolid0 = 0.0, fineSurface0 = 0.0;
    float fineSolid1 = 0.0, fineSurface1 = 0.0;
    float fineSolid2 = 0.0, fineSurface2 = 0.0;
    float fineSolid3 = 0.0, fineSurface3 = 0.0;
    evaluateCurvedObstacleAndSurfaceHeights(px + (float(baseEast + 0u) - 15.5) * kPatchSpacingMeters, cellNorth, fineSolid0, fineSurface0);
    evaluateCurvedObstacleAndSurfaceHeights(px + (float(baseEast + 1u) - 15.5) * kPatchSpacingMeters, cellNorth, fineSolid1, fineSurface1);
    evaluateCurvedObstacleAndSurfaceHeights(px + (float(baseEast + 2u) - 15.5) * kPatchSpacingMeters, cellNorth, fineSolid2, fineSurface2);
    evaluateCurvedObstacleAndSurfaceHeights(px + (float(baseEast + 3u) - 15.5) * kPatchSpacingMeters, cellNorth, fineSolid3, fineSurface3);
    probeOutput[0].localSolidHeightPatch[ty * 8u + tx] = float4(fineSolid0, fineSolid1, fineSolid2, fineSolid3);
    probeOutput[0].localSurfaceHeightPatch[ty * 8u + tx] = float4(fineSurface0, fineSurface1, fineSurface2, fineSurface3);

    const float coarseMinimumNorth = pn + (float(ty) - 16.0) * kCoarsePatchSpacingMeters;
    float coarseSolid0 = 0.0, coarseSurface0 = 0.0;
    float coarseSolid1 = 0.0, coarseSurface1 = 0.0;
    float coarseSolid2 = 0.0, coarseSurface2 = 0.0;
    float coarseSolid3 = 0.0, coarseSurface3 = 0.0;
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 0u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid0, coarseSurface0);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 1u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid1, coarseSurface1);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 2u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid2, coarseSurface2);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 3u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid3, coarseSurface3);
    probeOutput[0].coarseSolidHeightPatch[ty * 8u + tx] = float4(coarseSolid0, coarseSolid1, coarseSolid2, coarseSolid3);
    probeOutput[0].coarseSurfaceHeightPatch[ty * 8u + tx] = float4(coarseSurface0, coarseSurface1, coarseSurface2, coarseSurface3);

    if (tx != 0u || ty != 0u) {
        return;
    }

    float4 hitCoordinatesAndHeight = float4(0.0, 0.0, 0.0, 0.0);
    float4 depthTemperatureVelocity = float4(0.0, 2250.0, 0.0, 0.0);
    float4 ratesFootAndDomain = float4(0.0, 0.0, 0.0, 0.0);
    float4 summaryRanges = float4(0.0, 0.0, 0.0, 0.0);

    SurfaceCellState footState;
    uint footDomain = 0u;
    const float footCenterHeightMeters = evaluateCurvedSurfaceHeight(px, pn, footState, footDomain);
    float maximumFootSurfaceRateMetersPerSecond = footState.enthalpyAndRates.y;

    const float kFootCoreRadiusMeters = 0.12;
    const float kCapsuleRadiusMeters = 0.32;
    const float kCapsuleDiagonalMeters = 0.226274;
    const float kSolidPerimeterStepUpLimitMeters = 0.28;
    SurfaceCellState sampleState;
    uint sampleDomain = 0u;
    float footCoreHeightMeters = footCenterHeightMeters;

    float coreHeight = evaluateCurvedSurfaceHeight(px + kFootCoreRadiusMeters, pn, sampleState, sampleDomain);
    footCoreHeightMeters = max(footCoreHeightMeters, coreHeight);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);

    coreHeight = evaluateCurvedSurfaceHeight(px - kFootCoreRadiusMeters, pn, sampleState, sampleDomain);
    footCoreHeightMeters = max(footCoreHeightMeters, coreHeight);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);

    coreHeight = evaluateCurvedSurfaceHeight(px, pn + kFootCoreRadiusMeters, sampleState, sampleDomain);
    footCoreHeightMeters = max(footCoreHeightMeters, coreHeight);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);

    coreHeight = evaluateCurvedSurfaceHeight(px, pn - kFootCoreRadiusMeters, sampleState, sampleDomain);
    footCoreHeightMeters = max(footCoreHeightMeters, coreHeight);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);

    float footSurfaceHeightMeters = footCoreHeightMeters;

    // Sample full 0.32 m capsule perimeter (4 diagonals + 4 cardinals): include all mobile liquid wave
    // heights and climbable slopes (<= 0.28 m) in playerFootSurfaceHeightMeters, while keeping tall
    // solid cliffs strictly in horizontal capsule wall-blocking (#110, #127).
    const float heightNortheast = evaluateCurvedSurfaceHeight(px + kCapsuleDiagonalMeters, pn + kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightNortheast <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightNortheast);
    }

    const float heightSoutheast = evaluateCurvedSurfaceHeight(px + kCapsuleDiagonalMeters, pn - kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightSoutheast <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightSoutheast);
    }

    const float heightNorthwest = evaluateCurvedSurfaceHeight(px - kCapsuleDiagonalMeters, pn + kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightNorthwest <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightNorthwest);
    }

    const float heightSouthwest = evaluateCurvedSurfaceHeight(px - kCapsuleDiagonalMeters, pn - kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightSouthwest <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightSouthwest);
    }

    const float heightEast = evaluateCurvedSurfaceHeight(px + kCapsuleRadiusMeters, pn, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightEast <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightEast);
    }

    const float heightWest = evaluateCurvedSurfaceHeight(px - kCapsuleRadiusMeters, pn, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightWest <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightWest);
    }

    const float heightNorth = evaluateCurvedSurfaceHeight(px, pn + kCapsuleRadiusMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightNorth <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightNorth);
    }

    const float heightSouth = evaluateCurvedSurfaceHeight(px, pn - kCapsuleRadiusMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeMobileLiquidFraction(sampleState.enthalpyAndRates.w) * max(sampleState.depthMomentumTemperature.x, 0.0) > 0.05 ||
        heightSouth <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightSouth);
    }

    ratesFootAndDomain.z = footSurfaceHeightMeters;
    const float footEastH = max(heightEast, max(heightNortheast, heightSoutheast));
    const float footWestH = max(heightWest, max(heightNorthwest, heightSouthwest));
    const float footNorthH = max(heightNorth, max(heightNortheast, heightNorthwest));
    const float footSouthH = max(heightSouth, max(heightSoutheast, heightSouthwest));

    const float footMobileFraction = computeMobileLiquidFraction(footState.enthalpyAndRates.w);
    const float footMobileDepthMeters = max(footState.depthMomentumTemperature.x, 0.0) * footMobileFraction;

    const float3 rayOrigin = uniforms.rayOriginMeters.xyz;
    const float3 rayDirection = uniforms.rayDirectionUnit.xyz;
    // Authoritative derived slant reach from GpuSurfaceDomainConstants (covers D3 diagonal corners,
    // shift remainder, and negative relief from <= 40 km visibility altitude, #120).
    const float maximumDistanceMeters = max(uniforms.rayDirectionUnit.w, 1.0);

    const float d2Spacing = uniforms.domainSpacingsMeters[2];
    const float d2HalfSpan = 256.0 * d2Spacing;
    const float d2MinE = -d2HalfSpan - uniforms.domainRemainderEastMeters[2];
    const float d2MaxE = d2HalfSpan - uniforms.domainRemainderEastMeters[2];
    const float d2MinN = -d2HalfSpan - uniforms.domainRemainderNorthMeters[2];
    const float d2MaxN = d2HalfSpan - uniforms.domainRemainderNorthMeters[2];

    const float d3Spacing = uniforms.domainSpacingsMeters[3];
    const float d3HalfSpan = 256.0 * d3Spacing;
    const float d3MinE = -d3HalfSpan - uniforms.domainRemainderEastMeters[3];
    const float d3MaxE = d3HalfSpan - uniforms.domainRemainderEastMeters[3];
    const float d3MinN = -d3HalfSpan - uniforms.domainRemainderNorthMeters[3];
    const float d3MaxN = d3HalfSpan - uniforms.domainRemainderNorthMeters[3];
    const float dirN = -rayDirection.z;
    const float origN = -rayOrigin.z;
    const float d3CliffThresholdMeters = max(2.0, 2.0 * d3Spacing);

    float previousDistanceMeters = 0.05;
    float currentDistanceMeters = 0.05;
    bool hitD3Boundary = false;

    for (uint stepIndex = 0u; stepIndex < 1280u; ++stepIndex) {
        if (currentDistanceMeters > maximumDistanceMeters) {
            break;
        }
        float3 samplePoint = rayOrigin + rayDirection * currentDistanceMeters;
        float pointEastMeters = samplePoint.x;
        float pointNorthMeters = -samplePoint.z;

        const bool outsideD3 =
            (pointEastMeters < d3MinE || pointEastMeters > d3MaxE ||
             pointNorthMeters < d3MinN || pointNorthMeters > d3MaxN);
        if (outsideD3) {
            if (hitD3Boundary || stepIndex == 0u) {
                break;
            }
            // Clamp the final step onto the exact D3 boundary so oblique rays grazing the outer collar
            // (e.g. E=16338 m) never overshoot and miss before bisection (#108 P2).
            float tExit = currentDistanceMeters;
            if (rayDirection.x > 1.0e-6) tExit = min(tExit, (d3MaxE - rayOrigin.x) / rayDirection.x);
            else if (rayDirection.x < -1.0e-6) tExit = min(tExit, (d3MinE - rayOrigin.x) / rayDirection.x);
            if (dirN > 1.0e-6) tExit = min(tExit, (d3MaxN - origN) / dirN);
            else if (dirN < -1.0e-6) tExit = min(tExit, (d3MinN - origN) / dirN);
            if (tExit <= previousDistanceMeters + 1.0e-4) {
                break;
            }
            currentDistanceMeters = tExit;
            samplePoint = rayOrigin + rayDirection * currentDistanceMeters;
            pointEastMeters = clamp(samplePoint.x, d3MinE + 0.01, d3MaxE - 0.01);
            pointNorthMeters = clamp(-samplePoint.z, d3MinN + 0.01, d3MaxN - 0.01);
            hitD3Boundary = true;
        }

        const uint currentDomain = selectDomainForOffset(pointEastMeters, pointNorthMeters);
        bool foundHitBracket = false;
        float bracketLowerDistanceMeters = previousDistanceMeters;
        float bracketUpperDistanceMeters = currentDistanceMeters;
        float surfaceHeightMeters = 0.0;

        if (currentDomain == 3u && !hitD3Boundary) {
            // Exact 2D Amanatides-Woo (1987) DDA cell traversal across Domain 3 (64 m cells):
            // guarantees every single traversed D3 cell is tested across its exact [tCellEntry, tCellExit]
            // segment, including short corner clips (e.g. 12.76 m across a 64 x 64 m ridge cell, #120 P2).
            const float shiftedEast = pointEastMeters + uniforms.domainRemainderEastMeters[3];
            const float shiftedNorth = pointNorthMeters + uniforms.domainRemainderNorthMeters[3];
            const int cellEast = clamp(int(floor((shiftedEast + d3HalfSpan) / d3Spacing)), 0, 511);
            const int cellNorth = clamp(int(floor((shiftedNorth + d3HalfSpan) / d3Spacing)), 0, 511);

            float tExitEast = maximumDistanceMeters + 1.0;
            if (rayDirection.x > 1.0e-7) {
                const float boundaryEast = (float(cellEast + 1) * d3Spacing - d3HalfSpan) - uniforms.domainRemainderEastMeters[3];
                tExitEast = (boundaryEast - rayOrigin.x) / rayDirection.x;
            } else if (rayDirection.x < -1.0e-7) {
                const float boundaryEast = (float(cellEast) * d3Spacing - d3HalfSpan) - uniforms.domainRemainderEastMeters[3];
                tExitEast = (boundaryEast - rayOrigin.x) / rayDirection.x;
            }
            float tExitNorth = maximumDistanceMeters + 1.0;
            if (dirN > 1.0e-7) {
                const float boundaryNorth = (float(cellNorth + 1) * d3Spacing - d3HalfSpan) - uniforms.domainRemainderNorthMeters[3];
                tExitNorth = (boundaryNorth - origN) / dirN;
            } else if (dirN < -1.0e-7) {
                const float boundaryNorth = (float(cellNorth) * d3Spacing - d3HalfSpan) - uniforms.domainRemainderNorthMeters[3];
                tExitNorth = (boundaryNorth - origN) / dirN;
            }
            const float tCellExit = clamp(min(tExitEast, tExitNorth), currentDistanceMeters, maximumDistanceMeters);
            const float exitRayY = rayOrigin.y + rayDirection.y * tCellExit;
            const float minimumRayYInCell = min(samplePoint.y, exitRayY);

            SurfaceCellState cellState;
            const float cellRawElevationOffset = evaluateCellRawElevationOffset(3u, cellEast, cellNorth, cellState);
            const float cellCurvedHeightMeters =
                cellRawElevationOffset - computeCurvatureDropMeters(pointEastMeters, pointNorthMeters, uniforms.rayOriginMeters.w);

            // Conservative upper bound: bilinear interpolation in evaluateCurvedSurfaceHeightWithOffset is
            // active only when (hMax - hMin) <= d3CliffThresholdMeters, so no point in this cell can exceed
            // cellCurvedHeightMeters + d3CliffThresholdMeters. High rays skip with 1 cell fetch.
            if (minimumRayYInCell <= cellCurvedHeightMeters + d3CliffThresholdMeters + 1.0) {
                float previousSubDistance = previousDistanceMeters;
                const float spanMeters = max(tCellExit - currentDistanceMeters, 0.0);
                // Test entry, interior, and near-exit points strictly inside this D3 cell against the exact
                // rendered heightfield (matching evaluateCurvedSurfaceHeight including bilinear & Delaunay morph).
                for (uint subIndex = 0u; subIndex < 4u; ++subIndex) {
                    const float fraction = (subIndex == 3u) ? 0.995 : (float(subIndex) * (1.0 / 3.0));
                    const float testDistance = currentDistanceMeters + spanMeters * fraction;
                    const float3 testPoint = rayOrigin + rayDirection * testDistance;
                    SurfaceCellState testState;
                    uint testDomain = 0u;
                    const float testSurfaceHeight = evaluateCurvedSurfaceHeight(testPoint.x, -testPoint.z, testState, testDomain);
                    if (testPoint.y <= testSurfaceHeight) {
                        foundHitBracket = true;
                        bracketLowerDistanceMeters = previousSubDistance;
                        bracketUpperDistanceMeters = testDistance;
                        break;
                    }
                    previousSubDistance = testDistance;
                }
            }

            if (!foundHitBracket) {
                previousDistanceMeters = tCellExit;
                const float nextDistance = max(tCellExit + 0.005, currentDistanceMeters + 0.05);
                if (tCellExit >= maximumDistanceMeters - 1.0e-4) {
                    break;
                }
                currentDistanceMeters = nextDistance;
                continue;
            }
        } else {
            SurfaceCellState sampledState;
            uint hitDomain = 0u;
            surfaceHeightMeters = evaluateCurvedSurfaceHeight(pointEastMeters, pointNorthMeters, sampledState, hitDomain);
            if (samplePoint.y <= surfaceHeightMeters) {
                foundHitBracket = true;
                bracketLowerDistanceMeters = previousDistanceMeters;
                bracketUpperDistanceMeters = currentDistanceMeters;
            }
        }

        if (foundHitBracket) {
            float lowerDistanceMeters = bracketLowerDistanceMeters;
            float upperDistanceMeters = bracketUpperDistanceMeters;
            for (uint refinementIndex = 0u; refinementIndex < 8u; ++refinementIndex) {
                const float midpointDistanceMeters = 0.5 * (lowerDistanceMeters + upperDistanceMeters);
                const float3 midpointPosition = rayOrigin + rayDirection * midpointDistanceMeters;
                SurfaceCellState midpointState;
                uint midpointDomain = 0u;
                if (midpointPosition.y <= evaluateCurvedSurfaceHeight(midpointPosition.x, -midpointPosition.z, midpointState, midpointDomain)) {
                    upperDistanceMeters = midpointDistanceMeters;
                } else {
                    lowerDistanceMeters = midpointDistanceMeters;
                }
            }

            const float3 hitPoint = rayOrigin + rayDirection * upperDistanceMeters;
            const float hitEastMeters = hitPoint.x;
            const float hitNorthMeters = -hitPoint.z;
            SurfaceCellState finalState;
            uint finalDomain = 0u;
            float morphedAnomalyMeters = 0.0;
            evaluateCurvedSurfaceHeightWithOffset(hitEastMeters, hitNorthMeters, finalState, finalDomain, morphedAnomalyMeters);
            const float depthMeters = max(finalState.depthMomentumTemperature.x, 1.0e-3);

            hitCoordinatesAndHeight = float4(1.0, hitEastMeters, hitNorthMeters, morphedAnomalyMeters);
            depthTemperatureVelocity = float4(
                depthMeters,
                finalState.depthMomentumTemperature.w,
                finalState.depthMomentumTemperature.y / depthMeters,
                finalState.depthMomentumTemperature.z / depthMeters
            );
            ratesFootAndDomain = float4(
                finalState.enthalpyAndRates.y,
                finalState.enthalpyAndRates.z,
                footSurfaceHeightMeters,
                float(finalDomain)
            );
            summaryRanges = float4(
                finalState.substrateAndMaterial.x,
                finalState.substrateAndMaterial.y,
                finalState.enthalpyAndRates.w,
                finalState.substrateAndMaterial.z
            );
            break;
        }
        if (hitD3Boundary) {
            break;
        }

        previousDistanceMeters = currentDistanceMeters;
        const float altitudeAboveSurfaceMeters = max(0.05, samplePoint.y - surfaceHeightMeters);
        const float adaptiveStepMeters = clamp(
            0.35 * altitudeAboveSurfaceMeters + 0.008 * currentDistanceMeters,
            0.05,
            180.0
        );
        float nextDistanceMeters = currentDistanceMeters + adaptiveStepMeters;
        // Clamp D2 -> D3 transition onto the exact D2 exit boundary (+5 mm into the first D3 cell)
        // so DDA starts on the very first traversed D3 cell without skipping a corner (#120 P2).
        const float3 candidateNextPoint = rayOrigin + rayDirection * nextDistanceMeters;
        if (selectDomainForOffset(candidateNextPoint.x, -candidateNextPoint.z) == 3u) {
            float tExitD2 = nextDistanceMeters;
            if (rayDirection.x > 1.0e-7) tExitD2 = min(tExitD2, (d2MaxE - rayOrigin.x) / rayDirection.x);
            else if (rayDirection.x < -1.0e-7) tExitD2 = min(tExitD2, (d2MinE - rayOrigin.x) / rayDirection.x);
            if (dirN > 1.0e-7) tExitD2 = min(tExitD2, (d2MaxN - origN) / dirN);
            else if (dirN < -1.0e-7) tExitD2 = min(tExitD2, (d2MinN - origN) / dirN);
            if (tExitD2 > currentDistanceMeters) {
                nextDistanceMeters = min(nextDistanceMeters, tExitD2 + 0.005);
            }
        }
        currentDistanceMeters = nextDistanceMeters;
    }

    probeOutput[0].hitCoordinatesAndHeight = hitCoordinatesAndHeight;
    probeOutput[0].depthTemperatureVelocity = depthTemperatureVelocity;
    probeOutput[0].ratesFootAndDomain = ratesFootAndDomain;
    probeOutput[0].summaryRanges = summaryRanges;
    probeOutput[0].footNeighborHeights = float4(footEastH, footWestH, footNorthH, footSouthH);
    probeOutput[0].footPhysicsState = float4(
        footState.enthalpyAndRates.w,
        footState.depthMomentumTemperature.y / max(footState.depthMomentumTemperature.x, 1.0e-3),
        footState.depthMomentumTemperature.z / max(footState.depthMomentumTemperature.x, 1.0e-3),
        footState.substrateAndMaterial.y
    );
    probeOutput[0].footFluidAndPatchOrigin = float4(footMobileDepthMeters, px, pn, 1.0);
    probeOutput[0].footSurfaceDynamics = float4(
        maximumFootSurfaceRateMetersPerSecond,
        footState.depthMomentumTemperature.w,
        footCenterHeightMeters,
        0.0
    );
}
