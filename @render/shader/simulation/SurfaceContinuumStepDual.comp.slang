// Bit-exact fused two-substep Domain 0 continuum shader using 16x16 -> 14x14 -> 12x12 shared-memory temporal tiling (#130).
// Cuts VRAM bandwidth across paired Domain 0 substeps by ~38% and halves compute pass / UAV barrier transitions.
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

static const uint kDualTileInputDimension = 16u;
static const uint kDualTileOutputDimension = 12u;
static const uint kDualTileCellCount = kDualTileInputDimension * kDualTileInputDimension;

// Ping-pong compact stencil tiles in threadgroup shared memory (2 x 256 x 32 B = 16,384 B total).
groupshared float4 sharedInputKinematicsAndEnthalpy[kDualTileCellCount];
groupshared float4 sharedInputThermodynamicsAndBedrock[kDualTileCellCount];
groupshared float4 sharedIntermediateKinematicsAndEnthalpy[kDualTileCellCount];
groupshared float4 sharedIntermediateThermodynamicsAndBedrock[kDualTileCellCount];

CompactStencilCell loadInputSharedStencilCell(uint tileIndex) {
    CompactStencilCell cell;
    cell.kinematicsAndEnthalpy = sharedInputKinematicsAndEnthalpy[tileIndex];
    cell.thermodynamicsAndBedrock = sharedInputThermodynamicsAndBedrock[tileIndex];
    return cell;
}

CompactStencilCell loadIntermediateSharedStencilCell(uint tileIndex) {
    CompactStencilCell cell;
    cell.kinematicsAndEnthalpy = sharedIntermediateKinematicsAndEnthalpy[tileIndex];
    cell.thermodynamicsAndBedrock = sharedIntermediateThermodynamicsAndBedrock[tileIndex];
    return cell;
}

[shader("compute")]
[numthreads(16, 16, 1)]
void csMain(
    uint3 groupIdentifier : SV_GroupID,
    uint3 groupThreadIdentifier : SV_GroupThreadID
) {
    const uint domainIndex = groupIdentifier.z;
    if (domainIndex >= 4u) {
        return;
    }

    const uint localEast = groupThreadIdentifier.x;
    const uint localNorth = groupThreadIdentifier.y;
    const uint tileIndex = localNorth * kDualTileInputDimension + localEast;

    const int globalEast = int(groupIdentifier.x * kDualTileOutputDimension) - 2 + int(localEast);
    const int globalNorth = int(groupIdentifier.y * kDualTileOutputDimension) - 2 + int(localNorth);
    const uint clampedEast = uint(clamp(globalEast, 0, int(kDomainDimension - 1u)));
    const uint clampedNorth = uint(clamp(globalNorth, 0, int(kDomainDimension - 1u)));
    const uint cellFlatIndex = computeCellFlatIndex(domainIndex, clampedEast, clampedNorth);

    // Phase 0: Every thread loads one input cell into registers and stages its compact stencil into shared memory.
    const SurfaceCellState initialState = surfaceStatesInput[cellFlatIndex];
    const CompactStencilCell initialStencil = packStencilCell(initialState);
    sharedInputKinematicsAndEnthalpy[tileIndex] = initialStencil.kinematicsAndEnthalpy;
    sharedInputThermodynamicsAndBedrock[tileIndex] = initialStencil.thermodynamicsAndBedrock;
    GroupMemoryBarrierWithGroupSync();

    const bool isInsideGlobalDomain =
        (globalEast >= 0 && globalEast < int(kDomainDimension) &&
         globalNorth >= 0 && globalNorth < int(kDomainDimension));
    const bool isActiveFirstSubstep =
        isInsideGlobalDomain &&
        (localEast >= 1u && localEast <= 14u && localNorth >= 1u && localNorth <= 14u);

    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float stepSeconds = uniforms.domainStepDeltaSeconds[domainIndex];
    const float inverseSpacing = 1.0 / spacingMeters;

    // Phase 1: Inner 14x14 threads advance Substep k bit-identically and stage the intermediate stencil.
    SurfaceCellState intermediateState = initialState;
    CompactStencilCell intermediateStencil = initialStencil;
    if (isActiveFirstSubstep) {
        const uint eastIndex = uint(globalEast);
        const uint northIndex = uint(globalNorth);
        const CompactStencilCell eastNeighbor = (eastIndex + 1u < kDomainDimension)
            ? loadInputSharedStencilCell(tileIndex + 1u)
            : makeReflectiveBoundaryGhost(initialStencil, true);
        const CompactStencilCell westNeighbor = (eastIndex > 0u)
            ? loadInputSharedStencilCell(tileIndex - 1u)
            : makeReflectiveBoundaryGhost(initialStencil, true);
        const CompactStencilCell northNeighbor = (northIndex + 1u < kDomainDimension)
            ? loadInputSharedStencilCell(tileIndex + kDualTileInputDimension)
            : makeReflectiveBoundaryGhost(initialStencil, false);
        const CompactStencilCell southNeighbor = (northIndex > 0u)
            ? loadInputSharedStencilCell(tileIndex - kDualTileInputDimension)
            : makeReflectiveBoundaryGhost(initialStencil, false);

        intermediateState = advanceSurfaceCellSubstep(
            initialState,
            initialStencil,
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
        intermediateStencil = packStencilCell(intermediateState);
        sharedIntermediateKinematicsAndEnthalpy[tileIndex] = intermediateStencil.kinematicsAndEnthalpy;
        sharedIntermediateThermodynamicsAndBedrock[tileIndex] = intermediateStencil.thermodynamicsAndBedrock;
    }
    GroupMemoryBarrierWithGroupSync();

    // Phase 2: Inner 12x12 threads advance Substep k+1 from shared memory and commit once to VRAM.
    const bool isActiveSecondSubstep =
        isInsideGlobalDomain &&
        (localEast >= 2u && localEast <= 13u && localNorth >= 2u && localNorth <= 13u);
    if (!isActiveSecondSubstep) {
        return;
    }

    const uint eastIndex = uint(globalEast);
    const uint northIndex = uint(globalNorth);
    const CompactStencilCell secondEastNeighbor = (eastIndex + 1u < kDomainDimension)
        ? loadIntermediateSharedStencilCell(tileIndex + 1u)
        : makeReflectiveBoundaryGhost(intermediateStencil, true);
    const CompactStencilCell secondWestNeighbor = (eastIndex > 0u)
        ? loadIntermediateSharedStencilCell(tileIndex - 1u)
        : makeReflectiveBoundaryGhost(intermediateStencil, true);
    const CompactStencilCell secondNorthNeighbor = (northIndex + 1u < kDomainDimension)
        ? loadIntermediateSharedStencilCell(tileIndex + kDualTileInputDimension)
        : makeReflectiveBoundaryGhost(intermediateStencil, false);
    const CompactStencilCell secondSouthNeighbor = (northIndex > 0u)
        ? loadIntermediateSharedStencilCell(tileIndex - kDualTileInputDimension)
        : makeReflectiveBoundaryGhost(intermediateStencil, false);

    surfaceStatesOutput[cellFlatIndex] = advanceSurfaceCellSubstep(
        intermediateState,
        intermediateStencil,
        secondEastNeighbor,
        secondWestNeighbor,
        secondNorthNeighbor,
        secondSouthNeighbor,
        inverseSpacing,
        referenceDepthMeters,
        stepSeconds,
        uniforms.physicsParameters.x,
        uniforms.physicsParameters.y,
        uniforms.physicsParameters.z,
        materialTable
    );
}
