// Cohesive GPU crosshair raymarch (with exact D1..D3 smooth bilinear heightfield & live Delaunay D3
// outer-collar morph matching SurfaceEmitVisibleQuads #108), fluid buoyancy state, and exact D0-complete
// 32x32 fine (+/-2 m) + 32x32 coarse max-pooled (+/-16 m) solid-height collision patch probe (#110) (505 lines).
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
    float4 footNeighborHeights;      // x = +E, y = -E, z = +N, w = -N at capsule radius 0.32 m (#110)
    float4 footPhysicsState;         // x = solidFraction, y = flowVelE, z = flowVelN, w = gpuMaterialIndex
    float4 footFluidAndPatchOrigin;  // x = mobileFluidDepthMeters, y = patchCenterEast, z = patchCenterNorth, w = patchValidFlag
    float4 localSolidHeightPatch[256];  // 32x32 fine D0 solid-obstacle curved heights (+/-2.0 m at 0.125 m spacing)
    float4 coarseSolidHeightPatch[256]; // 32x32 coarse max-pooled solid-obstacle heights (+/-16.0 m at 1.0 m spacing)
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

float evaluateDirectCellSolidObstacleHeight(uint domainIndex, uint eastCell, uint northCell) {
    const float spacing = uniforms.domainSpacingsMeters[domainIndex];
    const float halfSpan = 256.0 * spacing;
    const float centerEast = (float(eastCell) + 0.5) * spacing - halfSpan - uniforms.domainRemainderEastMeters[domainIndex];
    const float centerNorth = (float(northCell) + 0.5) * spacing - halfSpan - uniforms.domainRemainderNorthMeters[domainIndex];
    SurfaceCellState st;
    const float rawElev = evaluateCellRawElevationOffset(domainIndex, int(eastCell), int(northCell), st);
    const float surfaceH = rawElev - computeCurvatureDropMeters(centerEast, centerNorth, uniforms.rayOriginMeters.w);
    const float mobileFrac = computeMobileLiquidFraction(st.enthalpyAndRates.w);
    return surfaceH - max(st.depthMomentumTemperature.x, 0.0) * mobileFrac;
}

float evaluateCurvedSolidObstacleHeight(float eastMeters, float northMeters) {
    SurfaceCellState st;
    uint dom = 0u;
    const float surfaceH = evaluateCurvedSurfaceHeight(eastMeters, northMeters, st, dom);
    const float mobileFrac = computeMobileLiquidFraction(st.enthalpyAndRates.w);
    return surfaceH - max(st.depthMomentumTemperature.x, 0.0) * mobileFrac;
}

// Exact conservative max-pool over EVERY D0 (0.125 m) and D1 (1.0 m) cell intersecting the 1.0 m x 1.0 m
// coarse collision cell so even a single-voxel-wide (0.125 m) solid cliff is guaranteed captured (#110 P1).
float evaluateCoarseMaxSolidObstacleHeight(float cellMinEastMeters, float cellMinNorthMeters) {
    float maxH = -1.0e9;
    const float cellMaxEastMeters = cellMinEastMeters + kCoarsePatchSpacingMeters;
    const float cellMaxNorthMeters = cellMinNorthMeters + kCoarsePatchSpacingMeters;

    const float d0Spacing = uniforms.domainSpacingsMeters[0];
    const float d0HalfSpan = 256.0 * d0Spacing;
    const float d0MinShiftedE = cellMinEastMeters + uniforms.domainRemainderEastMeters[0];
    const float d0MaxShiftedE = cellMaxEastMeters + uniforms.domainRemainderEastMeters[0];
    const float d0MinShiftedN = cellMinNorthMeters + uniforms.domainRemainderNorthMeters[0];
    const float d0MaxShiftedN = cellMaxNorthMeters + uniforms.domainRemainderNorthMeters[0];

    const bool overlapsD0 =
        (d0MaxShiftedE > -d0HalfSpan) && (d0MinShiftedE < d0HalfSpan) &&
        (d0MaxShiftedN > -d0HalfSpan) && (d0MinShiftedN < d0HalfSpan);
    const bool fullyInsideD0 =
        (d0MinShiftedE >= -d0HalfSpan) && (d0MaxShiftedE <= d0HalfSpan) &&
        (d0MinShiftedN >= -d0HalfSpan) && (d0MaxShiftedN <= d0HalfSpan);

    if (overlapsD0) {
        const int e0 = clamp(int(floor((d0MinShiftedE + d0HalfSpan) / d0Spacing)), 0, 511);
        const int e1 = clamp(int(floor((d0MaxShiftedE + d0HalfSpan - 1.0e-5) / d0Spacing)), 0, 511);
        const int n0 = clamp(int(floor((d0MinShiftedN + d0HalfSpan) / d0Spacing)), 0, 511);
        const int n1 = clamp(int(floor((d0MaxShiftedN + d0HalfSpan - 1.0e-5) / d0Spacing)), 0, 511);
        for (int cn = n0; cn <= n1; ++cn) {
            for (int ce = e0; ce <= e1; ++ce) {
                maxH = max(maxH, evaluateDirectCellSolidObstacleHeight(0u, uint(ce), uint(cn)));
            }
        }
    }

    if (!fullyInsideD0) {
        const float d1Spacing = uniforms.domainSpacingsMeters[1];
        const float d1HalfSpan = 256.0 * d1Spacing;
        const float d1MinShiftedE = cellMinEastMeters + uniforms.domainRemainderEastMeters[1];
        const float d1MaxShiftedE = cellMaxEastMeters + uniforms.domainRemainderEastMeters[1];
        const float d1MinShiftedN = cellMinNorthMeters + uniforms.domainRemainderNorthMeters[1];
        const float d1MaxShiftedN = cellMaxNorthMeters + uniforms.domainRemainderNorthMeters[1];
        const int e0 = clamp(int(floor((d1MinShiftedE + d1HalfSpan) / d1Spacing)), 0, 511);
        const int e1 = clamp(int(floor((d1MaxShiftedE + d1HalfSpan - 1.0e-5) / d1Spacing)), 0, 511);
        const int n0 = clamp(int(floor((d1MinShiftedN + d1HalfSpan) / d1Spacing)), 0, 511);
        const int n1 = clamp(int(floor((d1MaxShiftedN + d1HalfSpan - 1.0e-5) / d1Spacing)), 0, 511);
        for (int cn = n0; cn <= n1; ++cn) {
            for (int ce = e0; ce <= e1; ++ce) {
                maxH = max(maxH, evaluateDirectCellSolidObstacleHeight(1u, uint(ce), uint(cn)));
            }
        }
    }
    return maxH;
}

// Dispatched as (1, 4, 1) with [numthreads(8, 8, 1)] = 8x32 = 256 threads:
// - All 256 threads populate both fine (+/-2.0 m, 0.125 m) and coarse (+/-16.0 m, 1.0 m exact max-pooled) solid patches.
// - Thread (0, 0) also executes the crosshair raymarch and 8-point foot physics header.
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
    const float h0 = evaluateCurvedSolidObstacleHeight(px + (float(baseEast + 0u) - 15.5) * kPatchSpacingMeters, cellNorth);
    const float h1 = evaluateCurvedSolidObstacleHeight(px + (float(baseEast + 1u) - 15.5) * kPatchSpacingMeters, cellNorth);
    const float h2 = evaluateCurvedSolidObstacleHeight(px + (float(baseEast + 2u) - 15.5) * kPatchSpacingMeters, cellNorth);
    const float h3 = evaluateCurvedSolidObstacleHeight(px + (float(baseEast + 3u) - 15.5) * kPatchSpacingMeters, cellNorth);
    probeOutput[0].localSolidHeightPatch[ty * 8u + tx] = float4(h0, h1, h2, h3);

    const float coarseMinNorth = pn + (float(ty) - 16.0) * kCoarsePatchSpacingMeters;
    const float c0 = evaluateCoarseMaxSolidObstacleHeight(px + (float(baseEast + 0u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinNorth);
    const float c1 = evaluateCoarseMaxSolidObstacleHeight(px + (float(baseEast + 1u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinNorth);
    const float c2 = evaluateCoarseMaxSolidObstacleHeight(px + (float(baseEast + 2u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinNorth);
    const float c3 = evaluateCoarseMaxSolidObstacleHeight(px + (float(baseEast + 3u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinNorth);
    probeOutput[0].coarseSolidHeightPatch[ty * 8u + tx] = float4(c0, c1, c2, c3);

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

    const float kFootCoreRadiusMeters = 0.12;
    const float kCapsuleRadiusMeters = 0.32;
    const float kCapsuleDiagMeters = 0.226274;
    SurfaceCellState tmpState;
    uint tmpDomain = 0u;
    float footSurfaceHeightMeters = footCenterHeightMeters;
    footSurfaceHeightMeters = max(footSurfaceHeightMeters, evaluateCurvedSurfaceHeight(px + kFootCoreRadiusMeters, pn, tmpState, tmpDomain));
    footSurfaceHeightMeters = max(footSurfaceHeightMeters, evaluateCurvedSurfaceHeight(px - kFootCoreRadiusMeters, pn, tmpState, tmpDomain));
    footSurfaceHeightMeters = max(footSurfaceHeightMeters, evaluateCurvedSurfaceHeight(px, pn + kFootCoreRadiusMeters, tmpState, tmpDomain));
    footSurfaceHeightMeters = max(footSurfaceHeightMeters, evaluateCurvedSurfaceHeight(px, pn - kFootCoreRadiusMeters, tmpState, tmpDomain));
    ratesFootAndDomain.z = footSurfaceHeightMeters;

    const float hNE = evaluateCurvedSurfaceHeight(px + kCapsuleDiagMeters, pn + kCapsuleDiagMeters, tmpState, tmpDomain);
    const float hSE = evaluateCurvedSurfaceHeight(px + kCapsuleDiagMeters, pn - kCapsuleDiagMeters, tmpState, tmpDomain);
    const float hNW = evaluateCurvedSurfaceHeight(px - kCapsuleDiagMeters, pn + kCapsuleDiagMeters, tmpState, tmpDomain);
    const float hSW = evaluateCurvedSurfaceHeight(px - kCapsuleDiagMeters, pn - kCapsuleDiagMeters, tmpState, tmpDomain);
    const float footEastH = max(evaluateCurvedSurfaceHeight(px + kCapsuleRadiusMeters, pn, tmpState, tmpDomain), max(hNE, hSE));
    const float footWestH = max(evaluateCurvedSurfaceHeight(px - kCapsuleRadiusMeters, pn, tmpState, tmpDomain), max(hNW, hSW));
    const float footNorthH = max(evaluateCurvedSurfaceHeight(px, pn + kCapsuleRadiusMeters, tmpState, tmpDomain), max(hNE, hNW));
    const float footSouthH = max(evaluateCurvedSurfaceHeight(px, pn - kCapsuleRadiusMeters, tmpState, tmpDomain), max(hSE, hSW));

    const float footMobileFraction = computeMobileLiquidFraction(footState.enthalpyAndRates.w);
    const float footMobileDepthMeters = max(footState.depthMomentumTemperature.x, 0.0) * footMobileFraction;

    const float3 rayOrigin = uniforms.rayOriginMeters.xyz;
    const float3 rayDirection = uniforms.rayDirectionUnit.xyz;
    // Authoritative derived slant reach from GpuSurfaceDomainConstants (covers D3 diagonal corners,
    // shift remainder, and negative relief from <= 40 km visibility altitude, #120).
    const float maximumDistanceMeters = max(uniforms.rayDirectionUnit.w, 1.0);

    const float d3HalfSpan = 256.0 * uniforms.domainSpacingsMeters[3];
    const float d3MinE = -d3HalfSpan - uniforms.domainRemainderEastMeters[3];
    const float d3MaxE = d3HalfSpan - uniforms.domainRemainderEastMeters[3];
    const float d3MinN = -d3HalfSpan - uniforms.domainRemainderNorthMeters[3];
    const float d3MaxN = d3HalfSpan - uniforms.domainRemainderNorthMeters[3];

    float previousDistanceMeters = 0.05;
    float currentDistanceMeters = 0.05;
    bool hitD3Boundary = false;

    for (uint stepIndex = 0u; stepIndex < 384u; ++stepIndex) {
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
            const float dirN = -rayDirection.z;
            const float origN = -rayOrigin.z;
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

        SurfaceCellState sampledState;
        uint hitDomain = 0u;
        const float surfaceHeightMeters = evaluateCurvedSurfaceHeight(pointEastMeters, pointNorthMeters, sampledState, hitDomain);
        if (samplePoint.y <= surfaceHeightMeters) {
            float lowerDistanceMeters = previousDistanceMeters;
            float upperDistanceMeters = currentDistanceMeters;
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
            256.0
        );
        currentDistanceMeters += adaptiveStepMeters;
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
}
