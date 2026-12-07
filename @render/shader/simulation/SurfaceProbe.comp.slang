// Cohesive GPU crosshair raymarch, fluid buoyancy state, and multi-scale 32x32 fine (+/-2 m) + 32x32 coarse max-pooled (+/-16 m) solid-height collision patch probe (277 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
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
    float4 playerPositionAndPadding;
    float4 domainRemainderEastMeters;
    float4 domainRemainderNorthMeters;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<ProbeUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
RWStructuredBuffer<SurfaceProbeResult> probeOutput : register(u0, space1);
#else
ConstantBuffer<ProbeUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<SurfaceProbeResult> probeOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const float kPatchSpacingMeters = 0.125;
static const float kCoarsePatchSpacingMeters = 1.0;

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

SurfaceCellState fetchSurfaceState(float eastMeters, float northMeters, out uint chosenDomain) {
    chosenDomain = selectDomainForOffset(eastMeters, northMeters);
    const float cellSpacingMeters = uniforms.domainSpacingsMeters[chosenDomain];
    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float shiftedEastMeters = eastMeters + uniforms.domainRemainderEastMeters[chosenDomain];
    const float shiftedNorthMeters = northMeters + uniforms.domainRemainderNorthMeters[chosenDomain];
    const int eastCell = clamp(int(floor((shiftedEastMeters + halfSpanMeters) / cellSpacingMeters)), 0, 511);
    const int northCell = clamp(int(floor((shiftedNorthMeters + halfSpanMeters) / cellSpacingMeters)), 0, 511);
    const uint flatIndex = chosenDomain * kCellsPerDomain + uint(northCell) * kDomainDimension + uint(eastCell);
    return surfaceStates[flatIndex];
}

float evaluateCurvedSurfaceHeight(float eastMeters, float northMeters, out SurfaceCellState sampledState, out uint sampledDomain) {
    sampledState = fetchSurfaceState(eastMeters, northMeters, sampledDomain);
    const float planetRefDepth = uniforms.playerPositionAndPadding.z;
    const float planetaryFluidOffsetMeters =
        (sampledState.precisionAndThermodynamics.w > 0.0 && planetRefDepth > 0.0)
            ? (sampledState.precisionAndThermodynamics.w - planetRefDepth)
            : 0.0;
    const float freeSurfaceOffsetMeters =
        sampledState.substrateAndMaterial.x + planetaryFluidOffsetMeters +
        (sampledState.depthMomentumTemperature.x - uniforms.domainReferenceDepthsMeters[sampledDomain]);
    const float planetRadiusMeters = uniforms.rayOriginMeters.w;
    const float distanceSquaredMeters = eastMeters * eastMeters + northMeters * northMeters;
    const float curvatureDropMeters =
        (distanceSquaredMeters / (2.0 * planetRadiusMeters)) *
        (1.0 - distanceSquaredMeters / (12.0 * planetRadiusMeters * planetRadiusMeters));
    return freeSurfaceOffsetMeters - curvatureDropMeters;
}

float evaluateCurvedSolidObstacleHeight(float eastMeters, float northMeters) {
    SurfaceCellState st;
    uint dom = 0u;
    const float surfaceH = evaluateCurvedSurfaceHeight(eastMeters, northMeters, st, dom);
    const float mobileFrac = computeMobileLiquidFraction(st.enthalpyAndRates.w);
    return surfaceH - max(st.depthMomentumTemperature.x, 0.0) * mobileFrac;
}

float evaluateCoarseMaxSolidObstacleHeight(float cellMinEastMeters, float cellMinNorthMeters) {
    float maxH = -1.0e9;
    // Conservative 4x4 max-pool at 0.25 m sub-spacing across each 1.0 m x 1.0 m coarse cell so thin D0 cliffs
    // cannot slip between coarse samples during high-speed flight (#110 follow-up Finding 1).
    [unroll]
    for (uint sn = 0u; sn < 4u; ++sn) {
        const float n = cellMinNorthMeters + (float(sn) + 0.5) * 0.25;
        [unroll]
        for (uint se = 0u; se < 4u; ++se) {
            const float e = cellMinEastMeters + (float(se) + 0.5) * 0.25;
            maxH = max(maxH, evaluateCurvedSolidObstacleHeight(e, n));
        }
    }
    return maxH;
}

// Dispatched as (1, 4, 1) with [numthreads(8, 8, 1)] = 8x32 = 256 threads:
// - All 256 threads populate both fine (+/-2.0 m, 0.125 m) and coarse (+/-16.0 m, 1.0 m max-pooled) solid patches.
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

    // Populate 4 consecutive East cells of row `ty` in the 32x32 fine (+/- 2.0 m) & coarse (+/- 16.0 m) collision patches.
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

    // Sample foot core (+/-0.12 m) and 8-point circular capsule perimeter at PlayerRadius = 0.32 m.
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

    const float footDepth = max(footState.depthMomentumTemperature.x, 1.0e-3);
    const float footMobileFraction = computeMobileLiquidFraction(footState.enthalpyAndRates.w);
    const float footMobileDepthMeters = max(footState.depthMomentumTemperature.x, 0.0) * footMobileFraction;

    const float3 rayOrigin = uniforms.rayOriginMeters.xyz;
    const float3 rayDirection = uniforms.rayDirectionUnit.xyz;
    const float maximumDistanceMeters = min(uniforms.rayDirectionUnit.w, 45000.0);

    float previousDistanceMeters = 0.05;
    float currentDistanceMeters = 0.05;

    for (uint stepIndex = 0u; stepIndex < 256u; ++stepIndex) {
        if (currentDistanceMeters > maximumDistanceMeters) {
            break;
        }
        const float3 samplePoint = rayOrigin + rayDirection * currentDistanceMeters;
        const float pointEastMeters = samplePoint.x;
        const float pointNorthMeters = -samplePoint.z;

        if (max(abs(pointEastMeters), abs(pointNorthMeters)) > 16350.0) {
            break;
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
            evaluateCurvedSurfaceHeight(hitEastMeters, hitNorthMeters, finalState, finalDomain);
            const float depthMeters = max(finalState.depthMomentumTemperature.x, 1.0e-3);
            const float planetRefDepth = uniforms.playerPositionAndPadding.z;
            const float planetaryFluidOffsetMeters =
                (finalState.precisionAndThermodynamics.w > 0.0 && planetRefDepth > 0.0)
                    ? (finalState.precisionAndThermodynamics.w - planetRefDepth)
                    : 0.0;
            const float anomalyMeters =
                finalState.substrateAndMaterial.x + planetaryFluidOffsetMeters +
                (depthMeters - uniforms.domainReferenceDepthsMeters[finalDomain]);

            hitCoordinatesAndHeight = float4(1.0, hitEastMeters, hitNorthMeters, anomalyMeters);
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

        previousDistanceMeters = currentDistanceMeters;
        const float altitudeAboveSurfaceMeters = max(0.05, samplePoint.y - surfaceHeightMeters);
        const float stepSizeMeters = clamp(altitudeAboveSurfaceMeters * 0.45, 0.08, max(2.0, currentDistanceMeters * 0.08));
        currentDistanceMeters += stepSizeMeters;
    }

    probeOutput[0].hitCoordinatesAndHeight = hitCoordinatesAndHeight;
    probeOutput[0].depthTemperatureVelocity = depthTemperatureVelocity;
    probeOutput[0].ratesFootAndDomain = ratesFootAndDomain;
    probeOutput[0].summaryRanges = summaryRanges;
    probeOutput[0].footNeighborHeights = float4(footEastH, footWestH, footNorthH, footSouthH);
    probeOutput[0].footPhysicsState = float4(
        footState.enthalpyAndRates.w,
        footState.depthMomentumTemperature.y / footDepth,
        footState.depthMomentumTemperature.z / footDepth,
        footState.substrateAndMaterial.y
    );
    probeOutput[0].footFluidAndPatchOrigin = float4(footMobileDepthMeters, px, pn, 1.0);
}
