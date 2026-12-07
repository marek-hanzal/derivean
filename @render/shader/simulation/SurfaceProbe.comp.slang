// Cohesive GPU crosshair raymarch (with exact D1..D3 smooth bilinear heightfield & live Delaunay D3
// outer-collar morph matching SurfaceEmitVisibleQuads #108), density-coupled fluid buoyancy state, and
// exact D0-complete 32x32 fine (+/-2 m) + 32x32 coarse max-pooled (+/-16 m) solid + free-surface wave
// collision patch probe (#110, #120, #127) (1111 lines).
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

// Byte offsets matching GpuSurfaceProbeResult.hpp (16,512 B total wire payload).
// Written via RWByteAddressBuffer instead of RWStructuredBuffer<16512 B> to stay under D3D12's
// 2,048-byte structured-buffer element stride limit (#112 P2).
static const uint kHitCoordinatesAndHeightOffsetBytes = 0u;
static const uint kDepthTemperatureVelocityOffsetBytes = 16u;
static const uint kRatesFootAndDomainOffsetBytes = 32u;
static const uint kSummaryRangesOffsetBytes = 48u;
static const uint kFootNeighborHeightsOffsetBytes = 64u;
static const uint kFootPhysicsStateOffsetBytes = 80u;
static const uint kFootFluidAndPatchOriginOffsetBytes = 96u;
static const uint kFootSurfaceDynamicsOffsetBytes = 112u;
static const uint kProbeHeaderByteSize = 128u;
static const uint kPatchVectorByteStride = 16u;
static const uint kPatchPayloadByteSize = 256u * kPatchVectorByteStride; // 4,096 B per 32x32 float patch
static const uint kLocalSolidHeightPatchOffsetBytes = kProbeHeaderByteSize;
static const uint kCoarseSolidHeightPatchOffsetBytes = kProbeHeaderByteSize + kPatchPayloadByteSize;
static const uint kLocalSurfaceHeightPatchOffsetBytes = kProbeHeaderByteSize + 2u * kPatchPayloadByteSize;
static const uint kCoarseSurfaceHeightPatchOffsetBytes = kProbeHeaderByteSize + 3u * kPatchPayloadByteSize;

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
RWByteAddressBuffer probeOutput : register(u0, space1);
#else
ConstantBuffer<ProbeUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles;
StructuredBuffer<PlanetCellState> planetCellStates;
RWByteAddressBuffer probeOutput;
#endif

void storeProbeFloat4(uint byteOffset, float4 value) {
    probeOutput.Store4(byteOffset, asuint(value));
}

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

// Evaluates raw free-surface elevation offset (including D3 live Delaunay outer-collar morph already
// baked into the corner heights) directly from a fixed D3 hit-owner dual quad with zero buffer fetches,
// avoiding floor() boundary snapping across cliff/smooth discontinuities at long slant ranges (#120).
float evaluateDomain3OwnerQuadRawElevationOffset(
    float eastMeters,
    float northMeters,
    int quadEastStart,
    int quadNorthStart,
    bool isSmoothBilinear,
    float height00,
    float height10,
    float height01,
    float height11,
    float cellRawElevationOffset
) {
    if (!isSmoothBilinear) {
        return cellRawElevationOffset;
    }
    const float domain3SpacingMeters = uniforms.domainSpacingsMeters[3];
    const float domain3HalfSpanMeters = 256.0 * domain3SpacingMeters;
    const float bilinearFractionEast = clamp(
        (((eastMeters + uniforms.domainRemainderEastMeters[3]) + domain3HalfSpanMeters) / domain3SpacingMeters - 0.5) -
            float(quadEastStart),
        0.0,
        1.0
    );
    const float bilinearFractionNorth = clamp(
        (((northMeters + uniforms.domainRemainderNorthMeters[3]) + domain3HalfSpanMeters) / domain3SpacingMeters - 0.5) -
            float(quadNorthStart),
        0.0,
        1.0
    );
    return lerp(
        lerp(height00, height10, bilinearFractionEast),
        lerp(height01, height11, bilinearFractionEast),
        bilinearFractionNorth
    );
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
    const uint patchVectorByteOffset = (ty * 8u + tx) * kPatchVectorByteStride;
    storeProbeFloat4(
        kLocalSolidHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(fineSolid0, fineSolid1, fineSolid2, fineSolid3)
    );
    storeProbeFloat4(
        kLocalSurfaceHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(fineSurface0, fineSurface1, fineSurface2, fineSurface3)
    );

    const float coarseMinimumNorth = pn + (float(ty) - 16.0) * kCoarsePatchSpacingMeters;
    float coarseSolid0 = 0.0, coarseSurface0 = 0.0;
    float coarseSolid1 = 0.0, coarseSurface1 = 0.0;
    float coarseSolid2 = 0.0, coarseSurface2 = 0.0;
    float coarseSolid3 = 0.0, coarseSurface3 = 0.0;
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 0u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid0, coarseSurface0);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 1u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid1, coarseSurface1);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 2u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid2, coarseSurface2);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 3u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid3, coarseSurface3);
    storeProbeFloat4(
        kCoarseSolidHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(coarseSolid0, coarseSolid1, coarseSolid2, coarseSolid3)
    );
    storeProbeFloat4(
        kCoarseSurfaceHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(coarseSurface0, coarseSurface1, coarseSurface2, coarseSurface3)
    );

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

    // Hoisted outside the 1280-step loop so D3 hit-owner fields are zero-initialized once rather than
    // per DDA cell traversal (#120 Pass 2).
    bool hitOwnerIsOneSidedBoundary = false;
    bool hitOwnerIsSmoothBilinear = false;
    int hitOwnerQuadEastStart = 0;
    int hitOwnerQuadNorthStart = 0;
    float hitOwnerHeight00 = 0.0;
    float hitOwnerHeight10 = 0.0;
    float hitOwnerHeight01 = 0.0;
    float hitOwnerHeight11 = 0.0;
    float hitOwnerCellRawElevationOffset = 0.0;
    SurfaceCellState hitOwnerCellState;
    hitOwnerCellState.depthMomentumTemperature = float4(0.0, 0.0, 0.0, 0.0);
    hitOwnerCellState.enthalpyAndRates = float4(0.0, 0.0, 0.0, 0.0);
    hitOwnerCellState.substrateAndMaterial = float4(0.0, 0.0, 0.0, 0.0);
    hitOwnerCellState.precisionAndThermodynamics = float4(0.0, 0.0, 0.0, 0.0);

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
        bool hasDomain3HitOwner = false;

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
            const float3 exitPoint = rayOrigin + rayDirection * tCellExit;
            const float minimumRayYInCell = min(samplePoint.y, exitPoint.y);

            SurfaceCellState cellState;
            const float cellRawElevationOffset = evaluateCellRawElevationOffset(3u, cellEast, cellNorth, cellState);
            const float planetRadiusMeters = max(uniforms.rayOriginMeters.w, 1.0);
            const float minimumCurvatureDropInCell = min(
                computeCurvatureDropMeters(pointEastMeters, pointNorthMeters, planetRadiusMeters),
                computeCurvatureDropMeters(exitPoint.x, -exitPoint.z, planetRadiusMeters)
            );
            const float cellMaximumCurvedHeightMeters = cellRawElevationOffset - minimumCurvatureDropInCell;

            // Conservative upper bound: bilinear interpolation in evaluateCurvedSurfaceHeightWithOffset is
            // active only when (hMax - hMin) <= d3CliffThresholdMeters, so no point in this cell can exceed
            // cellMaximumCurvedHeightMeters + d3CliffThresholdMeters. High rays skip with 1 cell fetch.
            if (minimumRayYInCell <= cellMaximumCurvedHeightMeters + d3CliffThresholdMeters + 2.0) {
                // Subdivide [currentDistanceMeters, tCellExit] at any primal-cell centerline crossings
                // (cellEast + 0.5, cellNorth + 0.5) so each sub-interval stays inside one fixed dual bilinear
                // quad (quadEast0, quadNorth0)..(quadEast1, quadNorth1) where ray clearance y(lambda) - h_curved(lambda)
                // is a single exact quadratic with at most one interior minimum (#120, Amanatides & Woo 1987).
                float subIntervalBoundaries[4] = {currentDistanceMeters, 0.0, 0.0, 0.0};
                uint subBoundaryCount = 1u;

                float interiorCrossingDistances[2] = {0.0, 0.0};
                uint interiorCrossingCount = 0u;
                if (abs(rayDirection.x) > 1.0e-7) {
                    const float centerlineEastMeters =
                        ((float(cellEast) + 0.5) * d3Spacing - d3HalfSpan) - uniforms.domainRemainderEastMeters[3];
                    const float crossingDistanceEast = (centerlineEastMeters - rayOrigin.x) / rayDirection.x;
                    if (crossingDistanceEast > currentDistanceMeters + 1.0e-4 &&
                        crossingDistanceEast < tCellExit - 1.0e-4) {
                        interiorCrossingDistances[interiorCrossingCount++] = crossingDistanceEast;
                    }
                }
                if (abs(dirN) > 1.0e-7) {
                    const float centerlineNorthMeters =
                        ((float(cellNorth) + 0.5) * d3Spacing - d3HalfSpan) - uniforms.domainRemainderNorthMeters[3];
                    const float crossingDistanceNorth = (centerlineNorthMeters - origN) / dirN;
                    if (crossingDistanceNorth > currentDistanceMeters + 1.0e-4 &&
                        crossingDistanceNorth < tCellExit - 1.0e-4) {
                        interiorCrossingDistances[interiorCrossingCount++] = crossingDistanceNorth;
                    }
                }
                if (interiorCrossingCount == 2u && interiorCrossingDistances[1] < interiorCrossingDistances[0]) {
                    const float swappedDistance = interiorCrossingDistances[0];
                    interiorCrossingDistances[0] = interiorCrossingDistances[1];
                    interiorCrossingDistances[1] = swappedDistance;
                }
                for (uint crossingIndex = 0u; crossingIndex < interiorCrossingCount; ++crossingIndex) {
                    if (interiorCrossingDistances[crossingIndex] > subIntervalBoundaries[subBoundaryCount - 1u] + 1.0e-4) {
                        subIntervalBoundaries[subBoundaryCount++] = interiorCrossingDistances[crossingIndex];
                    }
                }
                subIntervalBoundaries[subBoundaryCount++] = tCellExit;

                float previousSubDistance = previousDistanceMeters;
                for (uint subIntervalIndex = 0u; subIntervalIndex + 1u < subBoundaryCount; ++subIntervalIndex) {
                    const float subStartDistance = subIntervalBoundaries[subIntervalIndex];
                    const float subEndDistance = subIntervalBoundaries[subIntervalIndex + 1u];
                    const float3 subStartPoint = rayOrigin + rayDirection * subStartDistance;
                    const float3 subEndPoint = rayOrigin + rayDirection * subEndDistance;
                    const float subStartEast = subStartPoint.x;
                    const float subStartNorth = -subStartPoint.z;
                    const float subEndEast = subEndPoint.x;
                    const float subEndNorth = -subEndPoint.z;

                    const float midpointEast = 0.5 * (subStartEast + subEndEast);
                    const float midpointNorth = 0.5 * (subStartNorth + subEndNorth);
                    const float midpointDualEast =
                        ((midpointEast + uniforms.domainRemainderEastMeters[3]) + d3HalfSpan) / d3Spacing - 0.5;
                    const float midpointDualNorth =
                        ((midpointNorth + uniforms.domainRemainderNorthMeters[3]) + d3HalfSpan) / d3Spacing - 0.5;
                    const int quadEast0 = clamp(int(floor(midpointDualEast)), 0, 511);
                    const int quadNorth0 = clamp(int(floor(midpointDualNorth)), 0, 511);
                    const int quadEast1 = min(quadEast0 + 1, 511);
                    const int quadNorth1 = min(quadNorth0 + 1, 511);

                    SurfaceCellState cornerState00, cornerState10, cornerState01, cornerState11;
                    const float height00 = evaluateCellRawElevationOffset(3u, quadEast0, quadNorth0, cornerState00);
                    const float height10 = evaluateCellRawElevationOffset(3u, quadEast1, quadNorth0, cornerState10);
                    const float height01 = evaluateCellRawElevationOffset(3u, quadEast0, quadNorth1, cornerState01);
                    const float height11 = evaluateCellRawElevationOffset(3u, quadEast1, quadNorth1, cornerState11);
                    const float minimumQuadHeight = min(min(height00, height10), min(height01, height11));
                    const float maximumQuadHeight = max(max(height00, height10), max(height01, height11));
                    const bool isSmoothBilinearQuad = (maximumQuadHeight - minimumQuadHeight) <= d3CliffThresholdMeters;

                    const float startFractionEast = clamp(
                        (((subStartEast + uniforms.domainRemainderEastMeters[3]) + d3HalfSpan) / d3Spacing - 0.5) - float(quadEast0),
                        0.0,
                        1.0
                    );
                    const float startFractionNorth = clamp(
                        (((subStartNorth + uniforms.domainRemainderNorthMeters[3]) + d3HalfSpan) / d3Spacing - 0.5) - float(quadNorth0),
                        0.0,
                        1.0
                    );
                    const float endFractionEast = clamp(
                        (((subEndEast + uniforms.domainRemainderEastMeters[3]) + d3HalfSpan) / d3Spacing - 0.5) - float(quadEast0),
                        0.0,
                        1.0
                    );
                    const float endFractionNorth = clamp(
                        (((subEndNorth + uniforms.domainRemainderNorthMeters[3]) + d3HalfSpan) / d3Spacing - 0.5) - float(quadNorth0),
                        0.0,
                        1.0
                    );

                    // 1. One-sided start point of every sub-interval: on an interior primal-cell centerline
                    //    (subIntervalIndex > 0), the entering dual quad may switch between cliff and smooth
                    //    bilinear interpolation, causing a discontinuous jump strictly above the ray (#120).
                    {
                        const float startRawHeight = isSmoothBilinearQuad
                            ? lerp(lerp(height00, height10, startFractionEast), lerp(height01, height11, startFractionEast), startFractionNorth)
                            : cellRawElevationOffset;
                        const float startCurvedHeight =
                            startRawHeight - computeCurvatureDropMeters(subStartEast, subStartNorth, planetRadiusMeters);
                        if (subStartPoint.y <= startCurvedHeight) {
                            foundHitBracket = true;
                            if (subIntervalIndex == 0u) {
                                bracketLowerDistanceMeters = previousSubDistance;
                                bracketUpperDistanceMeters = subStartDistance;
                                hasDomain3HitOwner = false;
                            } else {
                                hasDomain3HitOwner = true;
                                hitOwnerIsOneSidedBoundary = true;
                                hitOwnerIsSmoothBilinear = isSmoothBilinearQuad;
                                hitOwnerQuadEastStart = quadEast0;
                                hitOwnerQuadNorthStart = quadNorth0;
                                hitOwnerHeight00 = height00;
                                hitOwnerHeight10 = height10;
                                hitOwnerHeight01 = height01;
                                hitOwnerHeight11 = height11;
                                hitOwnerCellRawElevationOffset = cellRawElevationOffset;
                                hitOwnerCellState = cellState;
                                bracketLowerDistanceMeters = subStartDistance;
                                bracketUpperDistanceMeters = subStartDistance;
                            }
                            break;
                        }
                        previousSubDistance = subStartDistance;
                    }

                    // 2. Exact analytic interior minimum of ray clearance f(lambda) = y(lambda) - h_curved(lambda)
                    //    across lambda in (0, 1) on this constant dual bilinear quad.
                    const float deltaFractionEast = endFractionEast - startFractionEast;
                    const float deltaFractionNorth = endFractionNorth - startFractionNorth;
                    float bilinearLinearCoefficient = 0.0;
                    float bilinearQuadraticCoefficient = 0.0;
                    if (isSmoothBilinearQuad) {
                        bilinearLinearCoefficient =
                            ((height10 - height00) * (1.0 - startFractionNorth) +
                             (height11 - height01) * startFractionNorth) * deltaFractionEast +
                            ((height01 - height00) * (1.0 - startFractionEast) +
                             (height11 - height10) * startFractionEast) * deltaFractionNorth;
                        bilinearQuadraticCoefficient =
                            (height00 - height10 - height01 + height11) * deltaFractionEast * deltaFractionNorth;
                    }
                    const float deltaEastMeters = subEndEast - subStartEast;
                    const float deltaNorthMeters = subEndNorth - subStartNorth;
                    const float deltaRayYMeters = subEndPoint.y - subStartPoint.y;
                    const float curvatureLinearCoefficient =
                        (subStartEast * deltaEastMeters + subStartNorth * deltaNorthMeters) / planetRadiusMeters;
                    const float curvatureQuadraticCoefficient =
                        (deltaEastMeters * deltaEastMeters + deltaNorthMeters * deltaNorthMeters) / (2.0 * planetRadiusMeters);
                    const float clearanceQuadraticA = curvatureQuadraticCoefficient - bilinearQuadraticCoefficient;
                    const float clearanceLinearB =
                        deltaRayYMeters + curvatureLinearCoefficient - bilinearLinearCoefficient;
                    if (clearanceQuadraticA > 1.0e-12) {
                        const float stationaryLambda = -clearanceLinearB / (2.0 * clearanceQuadraticA);
                        if (stationaryLambda > 0.0 && stationaryLambda < 1.0) {
                            const float stationaryDistance =
                                subStartDistance + stationaryLambda * (subEndDistance - subStartDistance);
                            const float3 stationaryPoint = rayOrigin + rayDirection * stationaryDistance;
                            const float stationaryFractionEast =
                                startFractionEast + stationaryLambda * deltaFractionEast;
                            const float stationaryFractionNorth =
                                startFractionNorth + stationaryLambda * deltaFractionNorth;
                            const float stationaryRawHeight = isSmoothBilinearQuad
                                ? lerp(
                                      lerp(height00, height10, stationaryFractionEast),
                                      lerp(height01, height11, stationaryFractionEast),
                                      stationaryFractionNorth
                                  )
                                : cellRawElevationOffset;
                            const float stationaryCurvedHeight =
                                stationaryRawHeight -
                                computeCurvatureDropMeters(stationaryPoint.x, -stationaryPoint.z, planetRadiusMeters);
                            if (stationaryPoint.y <= stationaryCurvedHeight) {
                                foundHitBracket = true;
                                hasDomain3HitOwner = true;
                                hitOwnerIsOneSidedBoundary = false;
                                hitOwnerIsSmoothBilinear = isSmoothBilinearQuad;
                                hitOwnerQuadEastStart = quadEast0;
                                hitOwnerQuadNorthStart = quadNorth0;
                                hitOwnerHeight00 = height00;
                                hitOwnerHeight10 = height10;
                                hitOwnerHeight01 = height01;
                                hitOwnerHeight11 = height11;
                                hitOwnerCellRawElevationOffset = cellRawElevationOffset;
                                hitOwnerCellState = cellState;
                                bracketLowerDistanceMeters = previousSubDistance;
                                bracketUpperDistanceMeters = stationaryDistance;
                                break;
                            }
                            previousSubDistance = stationaryDistance;
                        }
                    }

                    // 3. Sub-interval exit point (exact continuous value on this cell's boundary / corner).
                    const float endRawHeight = isSmoothBilinearQuad
                        ? lerp(lerp(height00, height10, endFractionEast), lerp(height01, height11, endFractionEast), endFractionNorth)
                        : cellRawElevationOffset;
                    const float endCurvedHeight =
                        endRawHeight - computeCurvatureDropMeters(subEndEast, subEndNorth, planetRadiusMeters);
                    if (subEndPoint.y <= endCurvedHeight) {
                        foundHitBracket = true;
                        hasDomain3HitOwner = true;
                        hitOwnerIsOneSidedBoundary = false;
                        hitOwnerIsSmoothBilinear = isSmoothBilinearQuad;
                        hitOwnerQuadEastStart = quadEast0;
                        hitOwnerQuadNorthStart = quadNorth0;
                        hitOwnerHeight00 = height00;
                        hitOwnerHeight10 = height10;
                        hitOwnerHeight01 = height01;
                        hitOwnerHeight11 = height11;
                        hitOwnerCellRawElevationOffset = cellRawElevationOffset;
                        hitOwnerCellState = cellState;
                        bracketLowerDistanceMeters = previousSubDistance;
                        bracketUpperDistanceMeters = subEndDistance;
                        break;
                    }
                    previousSubDistance = subEndDistance;
                }
            }

            if (!foundHitBracket) {
                previousDistanceMeters = tCellExit;
                const float cellAdvanceEpsilonMeters = max(0.005, tCellExit * 2.5e-7);
                const float nextDistance = max(tCellExit + cellAdvanceEpsilonMeters, currentDistanceMeters + 0.05);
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
            if (hasDomain3HitOwner) {
                if (!hitOwnerIsOneSidedBoundary) {
                    const float planetRadiusMeters = max(uniforms.rayOriginMeters.w, 1.0);
                    for (uint refinementIndex = 0u; refinementIndex < 12u; ++refinementIndex) {
                        const float midpointDistanceMeters = 0.5 * (lowerDistanceMeters + upperDistanceMeters);
                        const float3 midpointPosition = rayOrigin + rayDirection * midpointDistanceMeters;
                        const float midpointEastMeters = midpointPosition.x;
                        const float midpointNorthMeters = -midpointPosition.z;
                        const float midpointRawHeightMeters = evaluateDomain3OwnerQuadRawElevationOffset(
                            midpointEastMeters,
                            midpointNorthMeters,
                            hitOwnerQuadEastStart,
                            hitOwnerQuadNorthStart,
                            hitOwnerIsSmoothBilinear,
                            hitOwnerHeight00,
                            hitOwnerHeight10,
                            hitOwnerHeight01,
                            hitOwnerHeight11,
                            hitOwnerCellRawElevationOffset
                        );
                        const float midpointCurvedHeightMeters =
                            midpointRawHeightMeters -
                            computeCurvatureDropMeters(midpointEastMeters, midpointNorthMeters, planetRadiusMeters);
                        if (midpointPosition.y <= midpointCurvedHeightMeters) {
                            upperDistanceMeters = midpointDistanceMeters;
                        } else {
                            lowerDistanceMeters = midpointDistanceMeters;
                        }
                    }
                }
            } else {
                for (uint refinementIndex = 0u; refinementIndex < 12u; ++refinementIndex) {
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
            }

            const float3 hitPoint = rayOrigin + rayDirection * upperDistanceMeters;
            const float hitEastMeters = hitPoint.x;
            const float hitNorthMeters = -hitPoint.z;
            SurfaceCellState finalState;
            uint finalDomain = 0u;
            float morphedAnomalyMeters = 0.0;
            if (hasDomain3HitOwner) {
                finalState = hitOwnerCellState;
                finalDomain = 3u;
                morphedAnomalyMeters = evaluateDomain3OwnerQuadRawElevationOffset(
                    hitEastMeters,
                    hitNorthMeters,
                    hitOwnerQuadEastStart,
                    hitOwnerQuadNorthStart,
                    hitOwnerIsSmoothBilinear,
                    hitOwnerHeight00,
                    hitOwnerHeight10,
                    hitOwnerHeight01,
                    hitOwnerHeight11,
                    hitOwnerCellRawElevationOffset
                );
            } else {
                evaluateCurvedSurfaceHeightWithOffset(hitEastMeters, hitNorthMeters, finalState, finalDomain, morphedAnomalyMeters);
            }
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
        // Clamp D2 -> D3 transition onto the exact D2 exit boundary (ULP-safe epsilon into the first D3 cell)
        // so DDA starts on the very first traversed D3 cell without skipping a corner (#120 P2).
        const float3 candidateNextPoint = rayOrigin + rayDirection * nextDistanceMeters;
        if (selectDomainForOffset(candidateNextPoint.x, -candidateNextPoint.z) == 3u) {
            float tExitD2 = nextDistanceMeters;
            if (rayDirection.x > 1.0e-7) tExitD2 = min(tExitD2, (d2MaxE - rayOrigin.x) / rayDirection.x);
            else if (rayDirection.x < -1.0e-7) tExitD2 = min(tExitD2, (d2MinE - rayOrigin.x) / rayDirection.x);
            if (dirN > 1.0e-7) tExitD2 = min(tExitD2, (d2MaxN - origN) / dirN);
            else if (dirN < -1.0e-7) tExitD2 = min(tExitD2, (d2MinN - origN) / dirN);
            if (tExitD2 > currentDistanceMeters) {
                const float domain3EntryEpsilonMeters = max(0.005, tExitD2 * 2.5e-7);
                nextDistanceMeters = min(nextDistanceMeters, tExitD2 + domain3EntryEpsilonMeters);
            }
        }
        currentDistanceMeters = nextDistanceMeters;
    }

    storeProbeFloat4(kHitCoordinatesAndHeightOffsetBytes, hitCoordinatesAndHeight);
    storeProbeFloat4(kDepthTemperatureVelocityOffsetBytes, depthTemperatureVelocity);
    storeProbeFloat4(kRatesFootAndDomainOffsetBytes, ratesFootAndDomain);
    storeProbeFloat4(kSummaryRangesOffsetBytes, summaryRanges);
    storeProbeFloat4(
        kFootNeighborHeightsOffsetBytes,
        float4(footEastH, footWestH, footNorthH, footSouthH)
    );
    storeProbeFloat4(
        kFootPhysicsStateOffsetBytes,
        float4(
            footState.enthalpyAndRates.w,
            footState.depthMomentumTemperature.y / max(footState.depthMomentumTemperature.x, 1.0e-3),
            footState.depthMomentumTemperature.z / max(footState.depthMomentumTemperature.x, 1.0e-3),
            footState.substrateAndMaterial.y
        )
    );
    storeProbeFloat4(
        kFootFluidAndPatchOriginOffsetBytes,
        float4(footMobileDepthMeters, px, pn, 1.0)
    );
    storeProbeFloat4(
        kFootSurfaceDynamicsOffsetBytes,
        float4(
            maximumFootSurfaceRateMetersPerSecond,
            footState.depthMomentumTemperature.w,
            footCenterHeightMeters,
            0.0
        )
    );
}
