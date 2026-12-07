// GPU surface probe owns height sampling for crosshair targeting, capsule contact, and collision patches.
// The shared samplers preserve D1–D3 interpolation and D3 live terrain morphing (#108, #110, #120, #127).
// Ray traversal lives in SurfaceProbeRayTraversal.slang. (739 lines).
#include "simulation/ContinuumViscosity.slang"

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

// Byte offsets matching GpuSurfaceProbeResult.hpp.
// Written via RWByteAddressBuffer instead of a single large RWStructuredBuffer element to stay under D3D12's
// 2,048-byte structured-buffer element stride limit (#112 P2).
static const uint kHitCoordinatesAndHeightOffsetBytes = 0u;
static const uint kDepthTemperatureVelocityOffsetBytes = 16u;
static const uint kRatesFootAndDomainOffsetBytes = 32u;
static const uint kSummaryRangesOffsetBytes = 48u;
static const uint kFootNeighborHeightsOffsetBytes = 64u;
static const uint kFootPhysicsStateOffsetBytes = 80u;
static const uint kFootFluidAndPatchOriginOffsetBytes = 96u;
static const uint kFootDynamicsAndHitViscosityOffsetBytes = 112u;
static const uint kProbeHeaderByteSize = 128u;
static const uint kPatchVectorByteStride = 16u;
static const uint kPatchPayloadByteSize = 256u * kPatchVectorByteStride; // 4,096 B per 32x32 float patch
static const uint kLocalSolidHeightPatchOffsetBytes = kProbeHeaderByteSize;
static const uint kCoarseSolidHeightPatchOffsetBytes = kProbeHeaderByteSize + kPatchPayloadByteSize;
static const uint kLocalSurfaceHeightPatchOffsetBytes = kProbeHeaderByteSize + 2u * kPatchPayloadByteSize;
static const uint kCoarseSurfaceHeightPatchOffsetBytes = kProbeHeaderByteSize + 3u * kPatchPayloadByteSize;
static const uint kCoarseLiquidDepthPatchOffsetBytes = kProbeHeaderByteSize + 4u * kPatchPayloadByteSize;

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
StructuredBuffer<GpuMaterialParameters> materialTable : register(t3, space0);
RWByteAddressBuffer probeOutput : register(u0, space1);
#else
ConstantBuffer<ProbeUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles;
StructuredBuffer<PlanetCellState> planetCellStates;
StructuredBuffer<GpuMaterialParameters> materialTable;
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

SurfaceCellState readSurfaceProbeCell(uint domainIndex, uint2 cell) {
    return surfaceStates[domainIndex * kCellsPerDomain + cell.y * kDomainDimension + cell.x];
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
    outState = readSurfaceProbeCell(domainIndex, uint2(ce, cn));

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

struct SurfaceHeightPatch {
    int2 minimumCell;
    float4 cornerHeightsMeters;
    bool interpolatesCellCenters;
};

float computeSurfaceCliffThresholdMeters(float spacingMeters) {
    return max(2.0, 2.0 * spacingMeters);
}

SurfaceHeightPatch readSurfaceHeightPatch(uint domainIndex, float2 cellCoordinate, float cellElevationMeters) {
    SurfaceHeightPatch patch;
    patch.minimumCell = int2(0, 0);
    patch.cornerHeightsMeters = float4(cellElevationMeters);
    patch.interpolatesCellCenters = false;
    if (domainIndex > 0u) {
        patch.minimumCell = clamp(int2(floor(cellCoordinate - 0.5)), 0, 511);
        const int2 maximumCell = min(patch.minimumCell + 1, 511);
        SurfaceCellState cornerState;
        const float southWestHeight = evaluateCellRawElevationOffset(
            domainIndex, patch.minimumCell.x, patch.minimumCell.y, cornerState
        );
        const float southEastHeight = evaluateCellRawElevationOffset(
            domainIndex, maximumCell.x, patch.minimumCell.y, cornerState
        );
        const float northWestHeight = evaluateCellRawElevationOffset(
            domainIndex, patch.minimumCell.x, maximumCell.y, cornerState
        );
        const float northEastHeight = evaluateCellRawElevationOffset(
            domainIndex, maximumCell.x, maximumCell.y, cornerState
        );
        const float minimumHeight = min(min(southWestHeight, southEastHeight), min(northWestHeight, northEastHeight));
        const float maximumHeight = max(max(southWestHeight, southEastHeight), max(northWestHeight, northEastHeight));
        if (maximumHeight - minimumHeight <= computeSurfaceCliffThresholdMeters(uniforms.domainSpacingsMeters[domainIndex])) {
            patch.cornerHeightsMeters = float4(southWestHeight, southEastHeight, northWestHeight, northEastHeight);
            patch.interpolatesCellCenters = true;
        }
    }
    return patch;
}

float2 computeSurfaceHeightPatchFraction(SurfaceHeightPatch patch, float2 cellCoordinate) {
    return saturate(cellCoordinate - 0.5 - float2(patch.minimumCell));
}

float evaluateSurfaceHeightPatch(float4 cornerHeightsMeters, float2 fraction) {
    return lerp(
        lerp(cornerHeightsMeters.x, cornerHeightsMeters.y, fraction.x),
        lerp(cornerHeightsMeters.z, cornerHeightsMeters.w, fraction.x),
        fraction.y
    );
}

float2 computeSurfaceCellCoordinate(uint domainIndex, float2 positionMeters) {
    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float2 remainderMeters = float2(
        uniforms.domainRemainderEastMeters[domainIndex], uniforms.domainRemainderNorthMeters[domainIndex]
    );
    return (positionMeters + remainderMeters + 256.0 * spacingMeters) / spacingMeters;
}

SurfaceHeightPatch readSurfaceHeightPatchAtPoint(
    float2 positionMeters,
    out SurfaceCellState cellState,
    out uint domainIndex,
    out float2 fraction
) {
    domainIndex = selectDomainForOffset(positionMeters.x, positionMeters.y);
    const float2 cellCoordinate = computeSurfaceCellCoordinate(domainIndex, positionMeters);
    const int2 cell = int2(floor(cellCoordinate));
    const float cellElevationMeters = evaluateCellRawElevationOffset(domainIndex, cell.x, cell.y, cellState);
    const SurfaceHeightPatch patch = readSurfaceHeightPatch(domainIndex, cellCoordinate, cellElevationMeters);
    fraction = computeSurfaceHeightPatchFraction(patch, cellCoordinate);
    return patch;
}

float evaluateCurvedSurfaceHeight(float eastMeters, float northMeters, out SurfaceCellState sampledState, out uint sampledDomain) {
    float2 fraction;
    const SurfaceHeightPatch patch = readSurfaceHeightPatchAtPoint(
        float2(eastMeters, northMeters), sampledState, sampledDomain, fraction
    );
    return evaluateSurfaceHeightPatch(patch.cornerHeightsMeters, fraction) -
        computeCurvatureDropMeters(eastMeters, northMeters, uniforms.rayOriginMeters.w);
}

float4 readProbeDepthMomentumAndBedrock(uint domainIndex, int2 cell) {
    const SurfaceCellState state = readSurfaceProbeCell(domainIndex, uint2(cell));
    return float4(state.depthMomentumTemperature.xyz, state.substrateAndMaterial.x);
}

SurfaceCellState sampleProbeCrosshairColumn(
    uint domainIndex, SurfaceHeightPatch patch, float2 fraction, SurfaceCellState owningCell
) {
    if (patch.interpolatesCellCenters) {
        const int2 maximumCell = min(patch.minimumCell + 1, 511);
        const float4 southWest = readProbeDepthMomentumAndBedrock(domainIndex, patch.minimumCell);
        const float4 southEast = readProbeDepthMomentumAndBedrock(domainIndex, int2(maximumCell.x, patch.minimumCell.y));
        const float4 northWest = readProbeDepthMomentumAndBedrock(domainIndex, int2(patch.minimumCell.x, maximumCell.y));
        const float4 northEast = readProbeDepthMomentumAndBedrock(domainIndex, maximumCell);
        const float4 column = lerp(lerp(southWest, southEast, fraction.x), lerp(northWest, northEast, fraction.x), fraction.y);
        // Keep momentum with its depth for velocity recovery. Material and phase metadata belong to the hit cell.
        owningCell.depthMomentumTemperature.xyz = column.xyz;
        owningCell.substrateAndMaterial.x = column.w;
    }
    return owningCell;
}

#include "simulation/SurfaceProbeRayTraversal.slang"

float computeProbeLiquidDepthMeters(SurfaceCellState cellState) {
    const float mobileDepthMeters =
        max(cellState.depthMomentumTemperature.x, 0.0) * computeMobileLiquidFraction(cellState.enthalpyAndRates.w);
    if (mobileDepthMeters == 0.0) {
        return 0.0;
    }

    // The continuum uses zero solid fraction to let granular layers flow under Coulomb friction.
    // For contact and buoyancy the grains support the player at the top of the layer.
    const uint materialIndex = min(uint(cellState.substrateAndMaterial.y + 0.5), 127u);
    const float granularCoulombRheologyModel = 2.0; // RheologyModel::GranularCoulomb
    return materialTable[materialIndex].rheologyParameters.x == granularCoulombRheologyModel ? 0.0 : mobileDepthMeters;
}

float2 computeProbeColumnVelocityMetersPerSecond(SurfaceCellState cellState) {
    const float depthMeters = cellState.depthMomentumTemperature.x;
    if (depthMeters <= 0.0) {
        return float2(0.0, 0.0);
    }

    return cellState.depthMomentumTemperature.yz / depthMeters;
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
        outSolidHeightMeters = outSurfaceHeightMeters - computeProbeLiquidDepthMeters(cellState);
        return;
    }

    SurfaceCellState cellState;
    uint sampledDomain = 0u;
    outSurfaceHeightMeters = evaluateCurvedSurfaceHeight(eastMeters, northMeters, cellState, sampledDomain);
    outSolidHeightMeters = outSurfaceHeightMeters - computeProbeLiquidDepthMeters(cellState);
}

// Exact conservative max-pool over EVERY D0 (0.125 m) and D1 (1.0 m) cell intersecting the 1.0 m x 1.0 m
// coarse collision cell so both single-voxel solid cliffs (#110) and dynamic liquid wave crests (#127)
// are captured in a single hoisted cell-state fetch pass (curvature drop varies by < 1.3 um across a 1 m
// cell inside +/-16 m and is hoisted outside the inner loop, #127 Pass 2).
void evaluateCoarseMaxObstacleAndSurfaceHeights(
    float cellMinimumEastMeters,
    float cellMinimumNorthMeters,
    out float outMaximumSolidHeightMeters,
    out float outMaximumSurfaceHeightMeters,
    out float outLiquidDepthAtMaximumSurfaceMeters
) {
    float maximumRawSolidOffsetMeters = -1.0e9;
    float maximumRawSurfaceOffsetMeters = -1.0e9;
    float depthAtMaximumSurfaceMeters = 0.0;
    bool containsWetColumn = false;
    bool containsDryColumn = false;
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
                const float rawSolidOffsetMeters = rawSurfaceOffsetMeters - computeProbeLiquidDepthMeters(cellState);
                maximumRawSurfaceOffsetMeters = max(maximumRawSurfaceOffsetMeters, rawSurfaceOffsetMeters);
                maximumRawSolidOffsetMeters = max(maximumRawSolidOffsetMeters, rawSolidOffsetMeters);

                const float mobileDepthMeters = rawSurfaceOffsetMeters - rawSolidOffsetMeters;
                const bool wetColumn = mobileDepthMeters > 0.05;
                containsWetColumn = containsWetColumn || wetColumn;
                containsDryColumn = containsDryColumn || !wetColumn;
                if (rawSurfaceOffsetMeters == maximumRawSurfaceOffsetMeters) {
                    depthAtMaximumSurfaceMeters = mobileDepthMeters;
                }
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
                const float rawSolidOffsetMeters = rawSurfaceOffsetMeters - computeProbeLiquidDepthMeters(cellState);
                maximumRawSurfaceOffsetMeters = max(maximumRawSurfaceOffsetMeters, rawSurfaceOffsetMeters);
                maximumRawSolidOffsetMeters = max(maximumRawSolidOffsetMeters, rawSolidOffsetMeters);

                const float mobileDepthMeters = rawSurfaceOffsetMeters - rawSolidOffsetMeters;
                const bool wetColumn = mobileDepthMeters > 0.05;
                containsWetColumn = containsWetColumn || wetColumn;
                containsDryColumn = containsDryColumn || !wetColumn;
                if (rawSurfaceOffsetMeters == maximumRawSurfaceOffsetMeters) {
                    depthAtMaximumSurfaceMeters = mobileDepthMeters;
                }
            }
        }
    }
    outMaximumSolidHeightMeters = maximumRawSolidOffsetMeters - coarseCellCurvatureDropMeters;
    outMaximumSurfaceHeightMeters = maximumRawSurfaceOffsetMeters - coarseCellCurvatureDropMeters;
    // Mixed cells cannot establish contact anywhere inside their pooled footprint.
    outLiquidDepthAtMaximumSurfaceMeters = containsWetColumn
        ? (containsDryColumn ? 0.0 : depthAtMaximumSurfaceMeters)
        : (containsDryColumn ? -1.0 : 0.0);
}

// Dispatched as (1, 4, 1) with [numthreads(8, 8, 1)] = 8x32 = 256 threads:
// - All 256 threads populate fine (+/-2.0 m, 0.125 m) and coarse (+/-16.0 m, 1.0 m exact max-pooled)
//   solid-obstacle and free-surface wave height patches in a single shared cell-read pass (#110, #127).
// - The first workgroup shares crosshair traversal. Thread (0, 0) writes the hit and capsule header.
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
    float coarseSolid0 = 0.0, coarseSurface0 = 0.0, coarseLiquidDepth0 = 0.0;
    float coarseSolid1 = 0.0, coarseSurface1 = 0.0, coarseLiquidDepth1 = 0.0;
    float coarseSolid2 = 0.0, coarseSurface2 = 0.0, coarseLiquidDepth2 = 0.0;
    float coarseSolid3 = 0.0, coarseSurface3 = 0.0, coarseLiquidDepth3 = 0.0;
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 0u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid0, coarseSurface0, coarseLiquidDepth0);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 1u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid1, coarseSurface1, coarseLiquidDepth1);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 2u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid2, coarseSurface2, coarseLiquidDepth2);
    evaluateCoarseMaxObstacleAndSurfaceHeights(px + (float(baseEast + 3u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid3, coarseSurface3, coarseLiquidDepth3);
    storeProbeFloat4(
        kCoarseSolidHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(coarseSolid0, coarseSolid1, coarseSolid2, coarseSolid3)
    );
    storeProbeFloat4(
        kCoarseSurfaceHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(coarseSurface0, coarseSurface1, coarseSurface2, coarseSurface3)
    );
    storeProbeFloat4(
        kCoarseLiquidDepthPatchOffsetBytes + patchVectorByteOffset,
        float4(coarseLiquidDepth0, coarseLiquidDepth1, coarseLiquidDepth2, coarseLiquidDepth3)
    );

    if (ty >= 8u) {
        return;
    }

    // Ray coordinates are East, North, Up for the local grids.
    const float3 rayOrigin = uniforms.rayOriginMeters.xzy * float3(1.0, -1.0, 1.0);
    const float3 rayDirection = uniforms.rayDirectionUnit.xzy * float3(1.0, -1.0, 1.0);
    const float maximumProbeDistance = max(uniforms.rayDirectionUnit.w, 1.0);
    const uint workerIndex = ty * 8u + tx;
    SurfaceProbeRayHit hit = (SurfaceProbeRayHit)0;
    bool foundHit = false;
    if (all(rayDirection.xy == 0.0)) {
        if (workerIndex == 0u) {
            foundHit = traceVerticalSurfaceProbe(rayOrigin, rayDirection.z, maximumProbeDistance, hit);
        }
    } else {
        foundHit = traceSurfaceProbeRay(rayOrigin, rayDirection, maximumProbeDistance, workerIndex, hit);
    }
    if (workerIndex != 0u) {
        return;
    }

    float4 hitCoordinatesAndHeight = float4(0.0, 0.0, 0.0, 0.0);
    float4 depthTemperatureVelocity = float4(0.0, 2250.0, 0.0, 0.0);
    float4 ratesFootAndDomain = float4(0.0, 0.0, 0.0, 0.0);
    float4 summaryRanges = float4(0.0, 0.0, 0.0, 0.0);
    float hitViscosityPascalSeconds = 0.0;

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
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightNortheast <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightNortheast);
    }

    const float heightSoutheast = evaluateCurvedSurfaceHeight(px + kCapsuleDiagonalMeters, pn - kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightSoutheast <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightSoutheast);
    }

    const float heightNorthwest = evaluateCurvedSurfaceHeight(px - kCapsuleDiagonalMeters, pn + kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightNorthwest <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightNorthwest);
    }

    const float heightSouthwest = evaluateCurvedSurfaceHeight(px - kCapsuleDiagonalMeters, pn - kCapsuleDiagonalMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightSouthwest <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightSouthwest);
    }

    const float heightEast = evaluateCurvedSurfaceHeight(px + kCapsuleRadiusMeters, pn, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightEast <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightEast);
    }

    const float heightWest = evaluateCurvedSurfaceHeight(px - kCapsuleRadiusMeters, pn, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightWest <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightWest);
    }

    const float heightNorth = evaluateCurvedSurfaceHeight(px, pn + kCapsuleRadiusMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightNorth <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightNorth);
    }

    const float heightSouth = evaluateCurvedSurfaceHeight(px, pn - kCapsuleRadiusMeters, sampleState, sampleDomain);
    maximumFootSurfaceRateMetersPerSecond = max(maximumFootSurfaceRateMetersPerSecond, sampleState.enthalpyAndRates.y);
    if (computeProbeLiquidDepthMeters(sampleState) > 0.05 ||
        heightSouth <= footCoreHeightMeters + kSolidPerimeterStepUpLimitMeters) {
        footSurfaceHeightMeters = max(footSurfaceHeightMeters, heightSouth);
    }

    ratesFootAndDomain.z = footSurfaceHeightMeters;
    const float footEastH = max(heightEast, max(heightNortheast, heightSoutheast));
    const float footWestH = max(heightWest, max(heightNorthwest, heightSouthwest));
    const float footNorthH = max(heightNorth, max(heightNortheast, heightNorthwest));
    const float footSouthH = max(heightSouth, max(heightSoutheast, heightSouthwest));

    const float footMobileDepthMeters = computeProbeLiquidDepthMeters(footState);

    if (foundHit) {
        const float2 hitPosition = rayOrigin.xy + rayDirection.xy * hit.distanceMeters;
        const float depthMeters = max(hit.cellState.depthMomentumTemperature.x, 0.0);
        hitCoordinatesAndHeight = float4(1.0, hitPosition, hit.rawElevationOffsetMeters);
        depthTemperatureVelocity = float4(
            depthMeters,
            hit.cellState.depthMomentumTemperature.w,
            computeProbeColumnVelocityMetersPerSecond(hit.cellState)
        );
        ratesFootAndDomain = float4(
            hit.cellState.enthalpyAndRates.y,
            hit.cellState.enthalpyAndRates.z,
            footSurfaceHeightMeters,
            float(hit.domainIndex)
        );
        summaryRanges = float4(
            hit.cellState.substrateAndMaterial.x,
            hit.cellState.substrateAndMaterial.y,
            hit.cellState.enthalpyAndRates.w,
            hit.cellState.substrateAndMaterial.z
        );
        const uint visibleMaterialIndex = min(uint(hit.cellState.substrateAndMaterial.y + 0.5), 127u);
        const uint thermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
            hit.cellState.precisionAndThermodynamics.z, visibleMaterialIndex, materialTable
        );
        hitViscosityPascalSeconds = evaluateSuspensionViscosityPascalSeconds(
            materialTable[thermodynamicMaterialIndex], thermodynamicMaterialIndex,
            hit.cellState.depthMomentumTemperature.w, hit.cellState.enthalpyAndRates.w
        );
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
            computeProbeColumnVelocityMetersPerSecond(footState),
            footState.substrateAndMaterial.y
        )
    );
    storeProbeFloat4(
        kFootFluidAndPatchOriginOffsetBytes,
        float4(footMobileDepthMeters, px, pn, 1.0)
    );
    storeProbeFloat4(
        kFootDynamicsAndHitViscosityOffsetBytes,
        float4(
            maximumFootSurfaceRateMetersPerSecond,
            footState.depthMomentumTemperature.w,
            footCenterHeightMeters,
            hitViscosityPascalSeconds
        )
    );
}
