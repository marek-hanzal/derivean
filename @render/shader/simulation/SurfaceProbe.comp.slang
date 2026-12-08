// Ray traversal, crosshair column sampling, and foot support each have their own include. (247 lines).
#include "simulation/math/AccurateSinc.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/ContinuumViscosity.slang"
#include "simulation/SurfaceColumnElevation.slang"
#include "simulation/SurfaceCellState.slang"

#include "simulation/surface/HorizonSeamTriangle.slang"
#include "simulation/surface/SurfaceCurvature.slang"
#include "simulation/surface/HorizonSeamSampling.slang"

#include "simulation/planet/PlanetCellState.slang"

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
static const uint kPatchDimension = 32u;
static const uint kPatchVectorByteStride = 16u;
static const uint kPatchPayloadByteSize = 256u * kPatchVectorByteStride; // 4,096 B per 32x32 float patch
static const uint kLocalSolidHeightPatchOffsetBytes = kProbeHeaderByteSize;
static const uint kCoarseSolidHeightPatchOffsetBytes = kProbeHeaderByteSize + kPatchPayloadByteSize;
static const uint kLocalSurfaceHeightPatchOffsetBytes = kProbeHeaderByteSize + 2u * kPatchPayloadByteSize;
static const uint kCoarseSurfaceHeightPatchOffsetBytes = kProbeHeaderByteSize + 3u * kPatchPayloadByteSize;
static const uint kCoarseLiquidDepthPatchOffsetBytes = kProbeHeaderByteSize + 4u * kPatchPayloadByteSize;
static const uint kLiquidContactPatchOffsetBytes = kProbeHeaderByteSize + 5u * kPatchPayloadByteSize;
static const uint kLiquidContactPatchDimension = 64u;
static const uint kFinePatchInsetColumns = (kLiquidContactPatchDimension - kPatchDimension) / 2u;
static const uint kLiquidColumnByteStride = 8u;
static const uint kLiquidContactPatchDescriptorOffsetBytes = kLiquidContactPatchOffsetBytes +
    kLiquidContactPatchDimension * kLiquidContactPatchDimension * kLiquidColumnByteStride;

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
static const float kCoarsePatchSpacingMeters = 1.0;

#include "simulation/probe/SurfaceProbeCellSampling.slang"
#include "simulation/probe/SurfaceHeightPatch.slang"
#include "simulation/probe/SurfaceProbeHeightInterpolation.slang"
#include "simulation/probe/SurfaceProbeColumnSampling.slang"
#include "simulation/probe/SurfaceProbeLiquidGeometry.slang"
#include "simulation/probe/SurfaceProbeRayTraversal.slang"
#include "simulation/probe/SurfaceProbeLiquidColumn.slang"
#include "simulation/probe/SurfaceProbeFootSupport.slang"
#include "simulation/probe/SurfaceProbeObstaclePatch.slang"
#include "simulation/probe/SurfaceProbeLiquidContactPatch.slang"

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastThread = dispatchThreadIdentifier.x;
    const uint northThread = dispatchThreadIdentifier.y;
    if (eastThread >= 8u || northThread >= kPatchDimension) {
        return;
    }

    const float2 probeCenterMeters = uniforms.playerPositionAndPadding.xy;
    const float domainZeroSpacingMeters = uniforms.domainSpacingsMeters[0];
    const float halfDomainSpanMeters = 0.5 * float(kDomainDimension) * domainZeroSpacingMeters;
    const float2 domainRemainderMeters = float2(uniforms.domainRemainderEastMeters[0], uniforms.domainRemainderNorthMeters[0]);
    const int2 firstLiquidDomainColumn = int2(floor(
        (probeCenterMeters + domainRemainderMeters + halfDomainSpanMeters) / domainZeroSpacingMeters
    )) - int2(kLiquidContactPatchDimension / 2u);
    const float2 firstLiquidColumnMinimumMeters =
        float2(firstLiquidDomainColumn) * domainZeroSpacingMeters - halfDomainSpanMeters - domainRemainderMeters;

    // The 32x32 fine patch occupies the middle of the 64x64 liquid patch on the same D0 grid.
    const uint firstEastPatchColumn = eastThread * 4u;
    const uint2 firstFineColumnOffset = uint2(firstEastPatchColumn, northThread) + kFinePatchInsetColumns;
    const int2 firstFineDomainColumn = firstLiquidDomainColumn + int2(firstFineColumnOffset);
    const float2 firstFineColumnCenterMeters =
        firstLiquidColumnMinimumMeters + (float2(firstFineColumnOffset) + 0.5) * domainZeroSpacingMeters;
    float fineSolid0 = 0.0, fineSurface0 = 0.0;
    float fineSolid1 = 0.0, fineSurface1 = 0.0;
    float fineSolid2 = 0.0, fineSurface2 = 0.0;
    float fineSolid3 = 0.0, fineSurface3 = 0.0;
    evaluateFineObstacleAndSurfaceHeights(firstFineDomainColumn, firstFineColumnCenterMeters, fineSolid0, fineSurface0);
    evaluateFineObstacleAndSurfaceHeights(firstFineDomainColumn + int2(1, 0), firstFineColumnCenterMeters + float2(domainZeroSpacingMeters, 0.0), fineSolid1, fineSurface1);
    evaluateFineObstacleAndSurfaceHeights(firstFineDomainColumn + int2(2, 0), firstFineColumnCenterMeters + float2(2.0 * domainZeroSpacingMeters, 0.0), fineSolid2, fineSurface2);
    evaluateFineObstacleAndSurfaceHeights(firstFineDomainColumn + int2(3, 0), firstFineColumnCenterMeters + float2(3.0 * domainZeroSpacingMeters, 0.0), fineSolid3, fineSurface3);
    const uint patchVectorByteOffset = (northThread * 8u + eastThread) * kPatchVectorByteStride;
    storeProbeFloat4(
        kLocalSolidHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(fineSolid0, fineSolid1, fineSolid2, fineSolid3)
    );
    storeProbeFloat4(
        kLocalSurfaceHeightPatchOffsetBytes + patchVectorByteOffset,
        float4(fineSurface0, fineSurface1, fineSurface2, fineSurface3)
    );

    const float coarseMinimumNorth = probeCenterMeters.y + (float(northThread) - 16.0) * kCoarsePatchSpacingMeters;
    float coarseSolid0 = 0.0, coarseSurface0 = 0.0, coarseLiquidDepth0 = 0.0;
    float coarseSolid1 = 0.0, coarseSurface1 = 0.0, coarseLiquidDepth1 = 0.0;
    float coarseSolid2 = 0.0, coarseSurface2 = 0.0, coarseLiquidDepth2 = 0.0;
    float coarseSolid3 = 0.0, coarseSurface3 = 0.0, coarseLiquidDepth3 = 0.0;
    evaluateCoarseMaxObstacleAndSurfaceHeights(probeCenterMeters.x + (float(firstEastPatchColumn + 0u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid0, coarseSurface0, coarseLiquidDepth0);
    evaluateCoarseMaxObstacleAndSurfaceHeights(probeCenterMeters.x + (float(firstEastPatchColumn + 1u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid1, coarseSurface1, coarseLiquidDepth1);
    evaluateCoarseMaxObstacleAndSurfaceHeights(probeCenterMeters.x + (float(firstEastPatchColumn + 2u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid2, coarseSurface2, coarseLiquidDepth2);
    evaluateCoarseMaxObstacleAndSurfaceHeights(probeCenterMeters.x + (float(firstEastPatchColumn + 3u) - 16.0) * kCoarsePatchSpacingMeters, coarseMinimumNorth, coarseSolid3, coarseSurface3, coarseLiquidDepth3);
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

    writeDomainZeroLiquidContactPatch(
        eastThread, northThread, probeCenterMeters, domainZeroSpacingMeters, firstLiquidDomainColumn, firstLiquidColumnMinimumMeters
    );

    if (northThread >= 8u) {
        return;
    }

    // Ray coordinates are East, North, Up for the local grids.
    const float3 rayOrigin = uniforms.rayOriginMeters.xzy * float3(1.0, -1.0, 1.0);
    const float3 rayDirection = uniforms.rayDirectionUnit.xzy * float3(1.0, -1.0, 1.0);
    const float maximumProbeDistance = max(uniforms.rayDirectionUnit.w, 1.0);
    const uint workerIndex = northThread * 8u + eastThread;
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

    const FootSurfaceSupport footSupport = evaluateFootSurfaceSupport(probeCenterMeters);
    const SurfaceCellState footState = footSupport.centerColumn;
    const float footSurfaceHeightMeters = footSupport.heightAndRate.x;
    ratesFootAndDomain.z = footSurfaceHeightMeters;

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
    storeProbeFloat4(kFootNeighborHeightsOffsetBytes, footSupport.directionalHeightsMeters);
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
        float4(footMobileDepthMeters, probeCenterMeters, 1.0)
    );
    storeProbeFloat4(
        kFootDynamicsAndHitViscosityOffsetBytes,
        float4(
            footSupport.heightAndRate.y,
            footState.depthMomentumTemperature.w,
            footSupport.centerHeightMeters,
            hitViscosityPascalSeconds
        )
    );
}
