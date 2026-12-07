// Single-substep 16x16 cooperative shared-memory surface continuum shader using SurfaceContinuumCommon (#130).
#include "simulation/SurfaceContinuumCommon.slang"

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
static const uint kTilePaddedDimension = 18u;
static const uint kTilePaddedCellCount = kTilePaddedDimension * kTilePaddedDimension;

// Compact neighbor stencil state shared across the 16x16 workgroup (32 B/cell -> 10,368 B total),
// cutting global VRAM reads per workgroup from 1,280 x 64 B down to 324 cells (~3.95x less read traffic, #130).
groupshared float4 sharedStencilKinematicsAndEnthalpy[kTilePaddedCellCount];
groupshared float4 sharedStencilThermodynamicsAndBedrock[kTilePaddedCellCount];

CompactStencilCell loadSharedStencilCell(uint tileIndex) {
    CompactStencilCell cell;
    cell.kinematicsAndEnthalpy = sharedStencilKinematicsAndEnthalpy[tileIndex];
    cell.thermodynamicsAndBedrock = sharedStencilThermodynamicsAndBedrock[tileIndex];
    return cell;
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

    // Cooperative zero-duplicate-read 18x18 tile load: each thread loads its own interior cell once into
    // registers (kept for outputState) and writes the 7 stencil floats to shared memory; only threads 0..67
    // load the 68 perimeter halo cells (324 total global loads vs 1,280 untiled = 3.95x less read traffic, #130).
    const uint clampedEastIndex = min(eastIndex, kDomainDimension - 1u);
    const uint clampedNorthIndex = min(northIndex, kDomainDimension - 1u);
    const uint centerIndex = computeCellFlatIndex(domainIndex, clampedEastIndex, clampedNorthIndex);
    const SurfaceCellState centerState = surfaceStatesInput[centerIndex];
    const CompactStencilCell centerStencil = packStencilCell(centerState);

    const uint localCenterEast = groupThreadIdentifier.x + 1u;
    const uint localCenterNorth = groupThreadIdentifier.y + 1u;
    const uint tileCenterIndex = localCenterNorth * kTilePaddedDimension + localCenterEast;
    sharedStencilKinematicsAndEnthalpy[tileCenterIndex] = centerStencil.kinematicsAndEnthalpy;
    sharedStencilThermodynamicsAndBedrock[tileCenterIndex] = centerStencil.thermodynamicsAndBedrock;

    if (groupThreadIndex < 68u) {
        uint haloTileEast = 0u;
        uint haloTileNorth = 0u;
        if (groupThreadIndex < 18u) {
            haloTileEast = groupThreadIndex;
            haloTileNorth = 0u;
        } else if (groupThreadIndex < 36u) {
            haloTileEast = groupThreadIndex - 18u;
            haloTileNorth = 17u;
        } else if (groupThreadIndex < 52u) {
            haloTileEast = 0u;
            haloTileNorth = (groupThreadIndex - 36u) + 1u;
        } else {
            haloTileEast = 17u;
            haloTileNorth = (groupThreadIndex - 52u) + 1u;
        }
        const int globalHaloEast = clamp(
            int(groupIdentifier.x * kTileInteriorDimension) - 1 + int(haloTileEast),
            0,
            int(kDomainDimension - 1u)
        );
        const int globalHaloNorth = clamp(
            int(groupIdentifier.y * kTileInteriorDimension) - 1 + int(haloTileNorth),
            0,
            int(kDomainDimension - 1u)
        );
        const SurfaceCellState haloLoadedState =
            surfaceStatesInput[computeCellFlatIndex(domainIndex, uint(globalHaloEast), uint(globalHaloNorth))];
        const CompactStencilCell haloPackedCell = packStencilCell(haloLoadedState);
        const uint haloTileIndex = haloTileNorth * kTilePaddedDimension + haloTileEast;
        sharedStencilKinematicsAndEnthalpy[haloTileIndex] = haloPackedCell.kinematicsAndEnthalpy;
        sharedStencilThermodynamicsAndBedrock[haloTileIndex] = haloPackedCell.thermodynamicsAndBedrock;
    }
    GroupMemoryBarrierWithGroupSync();

    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension) {
        return;
    }

    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float stepSeconds = uniforms.domainStepDeltaSeconds[domainIndex];
    const float inverseSpacing = 1.0 / spacingMeters;

    const CompactStencilCell eastNeighbor = (eastIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(tileCenterIndex + 1u)
        : makeReflectiveBoundaryGhost(centerStencil, true);
    const CompactStencilCell westNeighbor = (eastIndex > 0u)
        ? loadSharedStencilCell(tileCenterIndex - 1u)
        : makeReflectiveBoundaryGhost(centerStencil, true);
    const CompactStencilCell northNeighbor = (northIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(tileCenterIndex + kTilePaddedDimension)
        : makeReflectiveBoundaryGhost(centerStencil, false);
    const CompactStencilCell southNeighbor = (northIndex > 0u)
        ? loadSharedStencilCell(tileCenterIndex - kTilePaddedDimension)
        : makeReflectiveBoundaryGhost(centerStencil, false);

    surfaceStatesOutput[centerIndex] = advanceSurfaceCellSubstep(
        centerState,
        centerStencil,
        eastNeighbor,
        westNeighbor,
        northNeighbor,
        southNeighbor,
        inverseSpacing,
        referenceDepthMeters,
        stepSeconds,
        uniforms.physicsParameters.x,
        uniforms.physicsParameters.y,
        uniforms.physicsParameters.z,
        materialTable
    );
}
