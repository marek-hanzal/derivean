// Single-substep 16x16 cooperative shared-memory surface continuum shader with 20x20 stencil halo,
// exact workgroup CFL <= 0.499 fast path, and 18x18 Zalesak (1979) donor total-outflow-sum positivity limiter
// (#130, #131).
#include "simulation/surface/SurfaceGridAddressing.slang"
#include "simulation/surface/transport/AdvanceSurfaceCellSubstep.slang"
#include "simulation/surface/transport/SurfaceDonorOutflow.slang"
#include "simulation/surface/transport/SurfaceStencilCell.slang"
#include "simulation/surface/transport/SurfaceStencilHalo.slang"
#include "simulation/surface/transport/SurfaceStencilPacking.slang"
#include "simulation/surface/transport/SurfaceStepUniforms.slang"
#include "simulation/surface/transport/SurfaceTransportLimits.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceStepUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
#else
ConstantBuffer<SurfaceStepUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
#endif

static const uint kTileInteriorDimension = 16u;
static const uint kTilePaddedDimension = 20u;
static const uint kTilePaddedCellCount = kTilePaddedDimension * kTilePaddedDimension;
static const uint kDonorScaleTileDimension = 18u;
static const uint kDonorScaleTileCellCount = kDonorScaleTileDimension * kDonorScaleTileDimension;

// Compact 20x20 neighbor stencil (32 B/cell -> 12,800 B) + 18x18 donor outflow scales (1,296 B) + 4 B flag = 14,100 B.
// Whenever every cell in the 20x20 tile satisfies CFL <= 0.499, sharedWorkgroupNeedsDonorLimiter stays 0 and the
// donor-scale pass is skipped completely with bit-identical output (all scales == 1.0, #130, #131).
groupshared float4 sharedStencilKinematicsAndEnthalpy[kTilePaddedCellCount];
groupshared float4 sharedStencilThermodynamicsAndBedrock[kTilePaddedCellCount];
groupshared float sharedDonorOutflowScales[kDonorScaleTileCellCount];
groupshared uint sharedWorkgroupNeedsDonorLimiter;

CompactStencilCell loadSharedStencilCell(uint tileIndex) {
    CompactStencilCell cell;
    cell.kinematicsAndEnthalpy = sharedStencilKinematicsAndEnthalpy[tileIndex];
    cell.thermodynamicsAndBedrock = sharedStencilThermodynamicsAndBedrock[tileIndex];
    return cell;
}

float evaluateSharedCellDonorOutflowScale(
    uint stencilEast,
    uint stencilNorth,
    int globalEast,
    int globalNorth,
    float gravity,
    float maximumTotalOutflowPerDepth
) {
    if (globalEast < 0 || globalEast >= int(kDomainDimension) ||
        globalNorth < 0 || globalNorth >= int(kDomainDimension)) {
        return 1.0;
    }
    const uint stencilIndex = stencilNorth * kTilePaddedDimension + stencilEast;
    const CompactStencilCell cell = loadSharedStencilCell(stencilIndex);
    const CompactStencilCell eastCell = (globalEast + 1 < int(kDomainDimension))
        ? loadSharedStencilCell(stencilIndex + 1u)
        : makeReflectiveBoundaryGhost(cell, true);
    const CompactStencilCell westCell = (globalEast > 0)
        ? loadSharedStencilCell(stencilIndex - 1u)
        : makeReflectiveBoundaryGhost(cell, true);
    const CompactStencilCell northCell = (globalNorth + 1 < int(kDomainDimension))
        ? loadSharedStencilCell(stencilIndex + kTilePaddedDimension)
        : makeReflectiveBoundaryGhost(cell, false);
    const CompactStencilCell southCell = (globalNorth > 0)
        ? loadSharedStencilCell(stencilIndex - kTilePaddedDimension)
        : makeReflectiveBoundaryGhost(cell, false);
    return computeDonorOutflowScale(
        cell, eastCell, westCell, northCell, southCell, gravity, maximumTotalOutflowPerDepth
    );
}

[shader("compute")]
[numthreads(16, 16, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint3 groupIdentifier : SV_GroupID,
    uint3 groupThreadIdentifier : SV_GroupThreadID,
    uint groupThreadIndex : SV_GroupIndex
) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (domainIndex >= 4u) {
        return;
    }

    if (groupThreadIndex == 0u) {
        sharedWorkgroupNeedsDonorLimiter = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float stepSeconds = uniforms.domainStepDeltaSeconds[domainIndex];
    const float inverseSpacing = 1.0 / spacingMeters;
    const float gravity = uniforms.physicsParameters.x;
    const bool hasPositiveStep = (stepSeconds > 0.0);
    const float maximumSafeWaveSpeed =
        hasPositiveStep ? (kWorkgroupPositivityFastPathCourantLimit * spacingMeters / stepSeconds) : 0.0;

    // Phase 0: Cooperative zero-duplicate-read 20x20 stencil load and workgroup CFL fast-path check.
    const uint clampedEastIndex = min(eastIndex, kDomainDimension - 1u);
    const uint clampedNorthIndex = min(northIndex, kDomainDimension - 1u);
    const uint centerIndex = computeCellFlatIndex(domainIndex, clampedEastIndex, clampedNorthIndex);
    const SurfaceCellState centerState = surfaceStatesInput[centerIndex];
    const CompactStencilCell centerStencil = packStencilCell(centerState);

    const uint stencilCenterEast = groupThreadIdentifier.x + 2u;
    const uint stencilCenterNorth = groupThreadIdentifier.y + 2u;
    const uint stencilCenterIndex = stencilCenterNorth * kTilePaddedDimension + stencilCenterEast;
    sharedStencilKinematicsAndEnthalpy[stencilCenterIndex] = centerStencil.kinematicsAndEnthalpy;
    sharedStencilThermodynamicsAndBedrock[stencilCenterIndex] = centerStencil.thermodynamicsAndBedrock;

    bool threadDetectedHighWaveSpeed =
        hasPositiveStep && cellMayExceedPositivityBound(centerStencil, gravity, maximumSafeWaveSpeed);

    if (groupThreadIndex < 144u) {
        uint haloTileEast = 0u;
        uint haloTileNorth = 0u;
        computeTwoRingHaloTileCoordinates(groupThreadIndex, haloTileEast, haloTileNorth);
        const int globalHaloEast = clamp(
            int(groupIdentifier.x * kTileInteriorDimension) - 2 + int(haloTileEast),
            0,
            int(kDomainDimension - 1u)
        );
        const int globalHaloNorth = clamp(
            int(groupIdentifier.y * kTileInteriorDimension) - 2 + int(haloTileNorth),
            0,
            int(kDomainDimension - 1u)
        );
        const SurfaceCellState haloLoadedState =
            surfaceStatesInput[computeCellFlatIndex(domainIndex, uint(globalHaloEast), uint(globalHaloNorth))];
        const CompactStencilCell haloPackedCell = packStencilCell(haloLoadedState);
        const uint haloTileIndex = haloTileNorth * kTilePaddedDimension + haloTileEast;
        sharedStencilKinematicsAndEnthalpy[haloTileIndex] = haloPackedCell.kinematicsAndEnthalpy;
        sharedStencilThermodynamicsAndBedrock[haloTileIndex] = haloPackedCell.thermodynamicsAndBedrock;
        if (hasPositiveStep && cellMayExceedPositivityBound(haloPackedCell, gravity, maximumSafeWaveSpeed)) {
            threadDetectedHighWaveSpeed = true;
        }
    }
    if (threadDetectedHighWaveSpeed) {
        InterlockedOr(sharedWorkgroupNeedsDonorLimiter, 1u);
    }
    GroupMemoryBarrierWithGroupSync();

    // Phase 1 (workgroup-uniform slow path): Only executed when at least one cell in the 20x20 tile exceeds
    // CFL 0.499; otherwise every donor outflow scale is mathematically guaranteed to be 1.0 (#131).
    const uint scaleCenterEast = groupThreadIdentifier.x + 1u;
    const uint scaleCenterNorth = groupThreadIdentifier.y + 1u;
    const uint scaleCenterIndex = scaleCenterNorth * kDonorScaleTileDimension + scaleCenterEast;
    float centerDonorOutflowScale = 1.0;
    float eastDonorOutflowScale = 1.0;
    float westDonorOutflowScale = 1.0;
    float northDonorOutflowScale = 1.0;
    float southDonorOutflowScale = 1.0;

    if (sharedWorkgroupNeedsDonorLimiter != 0u) {
        const float maximumTotalOutflowPerDepth =
            hasPositiveStep ? (kDonorTotalOutflowFraction * spacingMeters / stepSeconds) : 0.0;
        centerDonorOutflowScale = evaluateSharedCellDonorOutflowScale(
            stencilCenterEast,
            stencilCenterNorth,
            int(eastIndex),
            int(northIndex),
            gravity,
            maximumTotalOutflowPerDepth
        );
        sharedDonorOutflowScales[scaleCenterIndex] = centerDonorOutflowScale;

        if (groupThreadIndex < 64u) {
            uint scaleHaloEast = 0u;
            uint scaleHaloNorth = 0u;
            computeOneRingScaleHaloCoordinates(groupThreadIndex, scaleHaloEast, scaleHaloNorth);
            const int globalScaleHaloEast = int(groupIdentifier.x * kTileInteriorDimension) - 1 + int(scaleHaloEast);
            const int globalScaleHaloNorth = int(groupIdentifier.y * kTileInteriorDimension) - 1 + int(scaleHaloNorth);
            sharedDonorOutflowScales[scaleHaloNorth * kDonorScaleTileDimension + scaleHaloEast] =
                evaluateSharedCellDonorOutflowScale(
                    scaleHaloEast + 1u,
                    scaleHaloNorth + 1u,
                    globalScaleHaloEast,
                    globalScaleHaloNorth,
                    gravity,
                    maximumTotalOutflowPerDepth
                );
        }
        GroupMemoryBarrierWithGroupSync();

        eastDonorOutflowScale = (eastIndex + 1u < kDomainDimension)
            ? sharedDonorOutflowScales[scaleCenterIndex + 1u]
            : centerDonorOutflowScale;
        westDonorOutflowScale = (eastIndex > 0u)
            ? sharedDonorOutflowScales[scaleCenterIndex - 1u]
            : centerDonorOutflowScale;
        northDonorOutflowScale = (northIndex + 1u < kDomainDimension)
            ? sharedDonorOutflowScales[scaleCenterIndex + kDonorScaleTileDimension]
            : centerDonorOutflowScale;
        southDonorOutflowScale = (northIndex > 0u)
            ? sharedDonorOutflowScales[scaleCenterIndex - kDonorScaleTileDimension]
            : centerDonorOutflowScale;
    }

    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension) {
        return;
    }

    const CompactStencilCell eastNeighbor = (eastIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(stencilCenterIndex + 1u)
        : makeReflectiveBoundaryGhost(centerStencil, true);
    const CompactStencilCell westNeighbor = (eastIndex > 0u)
        ? loadSharedStencilCell(stencilCenterIndex - 1u)
        : makeReflectiveBoundaryGhost(centerStencil, true);
    const CompactStencilCell northNeighbor = (northIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(stencilCenterIndex + kTilePaddedDimension)
        : makeReflectiveBoundaryGhost(centerStencil, false);
    const CompactStencilCell southNeighbor = (northIndex > 0u)
        ? loadSharedStencilCell(stencilCenterIndex - kTilePaddedDimension)
        : makeReflectiveBoundaryGhost(centerStencil, false);

    surfaceStatesOutput[centerIndex] = advanceSurfaceCellSubstep(
        centerState,
        centerStencil,
        eastNeighbor,
        westNeighbor,
        northNeighbor,
        southNeighbor,
        centerDonorOutflowScale,
        eastDonorOutflowScale,
        westDonorOutflowScale,
        northDonorOutflowScale,
        southDonorOutflowScale,
        inverseSpacing,
        stepSeconds,
        gravity,
        uniforms.physicsParameters.y,
        uniforms.physicsParameters.z,
        materialTable
    );
}
