// Cohesive bit-exact fused two-substep Domain 0 continuum shader using 20x20 -> 16x16 -> 12x12 shared-memory
// temporal tiling with in-place stencil reuse, exact workgroup CFL <= 0.499 fast path, and Zalesak (1979) donor
// total-outflow-sum positivity limiting (347 lines, #130, #131). Preserves 12x12 output tiling, uses 14,104 B
// shared memory, skips both donor-scale passes and barriers on normal CFL <= 0.499 tiles, and keeps bit-exact
// parity with two consecutive SurfaceContinuumStep dispatches across every interface and domain boundary.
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

static const uint kDualTileOutputDimension = 12u;
static const uint kDualTilePaddedDimension = 20u;
static const uint kDualTilePaddedCellCount = kDualTilePaddedDimension * kDualTilePaddedDimension;
static const uint kDualDonorScaleTileDimension = 18u;
static const uint kDualDonorScaleTileCellCount = kDualDonorScaleTileDimension * kDualDonorScaleTileDimension;

// Single reused 20x20 compact stencil tile (12,800 B) + 18x18 donor outflow scales (1,296 B) + 8 B flags = 14,104 B.
groupshared float4 sharedStencilKinematicsAndEnthalpy[kDualTilePaddedCellCount];
groupshared float4 sharedStencilThermodynamicsAndBedrock[kDualTilePaddedCellCount];
groupshared float sharedDonorOutflowScales[kDualDonorScaleTileCellCount];
groupshared uint sharedFirstSubstepNeedsLimiter;
groupshared uint sharedSecondSubstepNeedsLimiter;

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
    const uint stencilIndex = stencilNorth * kDualTilePaddedDimension + stencilEast;
    const CompactStencilCell cell = loadSharedStencilCell(stencilIndex);
    const CompactStencilCell eastCell = (globalEast + 1 < int(kDomainDimension))
        ? loadSharedStencilCell(stencilIndex + 1u)
        : makeReflectiveBoundaryGhost(cell, true);
    const CompactStencilCell westCell = (globalEast > 0)
        ? loadSharedStencilCell(stencilIndex - 1u)
        : makeReflectiveBoundaryGhost(cell, true);
    const CompactStencilCell northCell = (globalNorth + 1 < int(kDomainDimension))
        ? loadSharedStencilCell(stencilIndex + kDualTilePaddedDimension)
        : makeReflectiveBoundaryGhost(cell, false);
    const CompactStencilCell southCell = (globalNorth > 0)
        ? loadSharedStencilCell(stencilIndex - kDualTilePaddedDimension)
        : makeReflectiveBoundaryGhost(cell, false);
    return computeDonorOutflowScale(
        cell, eastCell, westCell, northCell, southCell, gravity, maximumTotalOutflowPerDepth
    );
}

[shader("compute")]
[numthreads(16, 16, 1)]
void csMain(
    uint3 groupIdentifier : SV_GroupID,
    uint3 groupThreadIdentifier : SV_GroupThreadID,
    uint groupThreadIndex : SV_GroupIndex
) {
    const uint domainIndex = groupIdentifier.z;
    if (domainIndex >= 4u) {
        return;
    }

    if (groupThreadIndex == 0u) {
        sharedFirstSubstepNeedsLimiter = 0u;
        sharedSecondSubstepNeedsLimiter = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const uint localEast = groupThreadIdentifier.x;
    const uint localNorth = groupThreadIdentifier.y;
    const uint stencilEast = localEast + 2u;
    const uint stencilNorth = localNorth + 2u;
    const uint stencilIndex = stencilNorth * kDualTilePaddedDimension + stencilEast;
    const uint scaleEast = localEast + 1u;
    const uint scaleNorth = localNorth + 1u;
    const uint scaleIndex = scaleNorth * kDualDonorScaleTileDimension + scaleEast;

    const int groupOutputOriginEast = int(groupIdentifier.x * kDualTileOutputDimension);
    const int groupOutputOriginNorth = int(groupIdentifier.y * kDualTileOutputDimension);
    const int globalEast = groupOutputOriginEast - 2 + int(localEast);
    const int globalNorth = groupOutputOriginNorth - 2 + int(localNorth);
    const uint clampedEast = uint(clamp(globalEast, 0, int(kDomainDimension - 1u)));
    const uint clampedNorth = uint(clamp(globalNorth, 0, int(kDomainDimension - 1u)));
    const uint cellFlatIndex = computeCellFlatIndex(domainIndex, clampedEast, clampedNorth);

    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float stepSeconds = uniforms.domainStepDeltaSeconds[domainIndex];
    const float inverseSpacing = 1.0 / spacingMeters;
    const float gravity = uniforms.physicsParameters.x;
    const bool hasPositiveStep = (stepSeconds > 0.0);
    const float maximumSafeWaveSpeed =
        hasPositiveStep ? (kWorkgroupPositivityFastPathCourantLimit * spacingMeters / stepSeconds) : 0.0;
    const float maximumTotalOutflowPerDepth =
        hasPositiveStep ? (kDonorTotalOutflowFraction * spacingMeters / stepSeconds) : 0.0;

    // Phase 0: Cooperative load of the 20x20 input stencil tile + workgroup CFL fast-path check.
    const SurfaceCellState initialState = surfaceStatesInput[cellFlatIndex];
    const CompactStencilCell initialStencil = packStencilCell(initialState);
    sharedStencilKinematicsAndEnthalpy[stencilIndex] = initialStencil.kinematicsAndEnthalpy;
    sharedStencilThermodynamicsAndBedrock[stencilIndex] = initialStencil.thermodynamicsAndBedrock;

    bool firstSubstepThreadHighWaveSpeed =
        hasPositiveStep && cellMayExceedPositivityBound(initialStencil, gravity, maximumSafeWaveSpeed);

    if (groupThreadIndex < 144u) {
        uint haloTileEast = 0u;
        uint haloTileNorth = 0u;
        computeTwoRingHaloTileCoordinates(groupThreadIndex, haloTileEast, haloTileNorth);
        const int globalHaloEast = clamp(
            groupOutputOriginEast - 4 + int(haloTileEast),
            0,
            int(kDomainDimension - 1u)
        );
        const int globalHaloNorth = clamp(
            groupOutputOriginNorth - 4 + int(haloTileNorth),
            0,
            int(kDomainDimension - 1u)
        );
        const SurfaceCellState haloLoadedState =
            surfaceStatesInput[computeCellFlatIndex(domainIndex, uint(globalHaloEast), uint(globalHaloNorth))];
        const CompactStencilCell haloPackedCell = packStencilCell(haloLoadedState);
        const uint haloTileIndex = haloTileNorth * kDualTilePaddedDimension + haloTileEast;
        sharedStencilKinematicsAndEnthalpy[haloTileIndex] = haloPackedCell.kinematicsAndEnthalpy;
        sharedStencilThermodynamicsAndBedrock[haloTileIndex] = haloPackedCell.thermodynamicsAndBedrock;
        if (hasPositiveStep && cellMayExceedPositivityBound(haloPackedCell, gravity, maximumSafeWaveSpeed)) {
            firstSubstepThreadHighWaveSpeed = true;
        }
    }
    if (firstSubstepThreadHighWaveSpeed) {
        InterlockedOr(sharedFirstSubstepNeedsLimiter, 1u);
    }
    GroupMemoryBarrierWithGroupSync();

    const bool isInsideGlobalDomain =
        (globalEast >= 0 && globalEast < int(kDomainDimension) &&
         globalNorth >= 0 && globalNorth < int(kDomainDimension));

    // Phase 1a (workgroup-uniform slow path): Skip completely when all 20x20 cells satisfy CFL <= 0.499.
    float firstCenterDonorOutflowScale = 1.0;
    float firstEastDonorScale = 1.0;
    float firstWestDonorScale = 1.0;
    float firstNorthDonorScale = 1.0;
    float firstSouthDonorScale = 1.0;

    if (sharedFirstSubstepNeedsLimiter != 0u) {
        firstCenterDonorOutflowScale = evaluateSharedCellDonorOutflowScale(
            stencilEast, stencilNorth, globalEast, globalNorth, gravity, maximumTotalOutflowPerDepth
        );
        sharedDonorOutflowScales[scaleIndex] = firstCenterDonorOutflowScale;

        if (groupThreadIndex < 64u) {
            uint scaleHaloEast = 0u;
            uint scaleHaloNorth = 0u;
            computeOneRingScaleHaloCoordinates(groupThreadIndex, scaleHaloEast, scaleHaloNorth);
            const int globalScaleHaloEast = groupOutputOriginEast - 3 + int(scaleHaloEast);
            const int globalScaleHaloNorth = groupOutputOriginNorth - 3 + int(scaleHaloNorth);
            sharedDonorOutflowScales[scaleHaloNorth * kDualDonorScaleTileDimension + scaleHaloEast] =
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

        if (isInsideGlobalDomain) {
            const uint eastIndex = uint(globalEast);
            const uint northIndex = uint(globalNorth);
            firstEastDonorScale = (eastIndex + 1u < kDomainDimension)
                ? sharedDonorOutflowScales[scaleIndex + 1u]
                : firstCenterDonorOutflowScale;
            firstWestDonorScale = (eastIndex > 0u)
                ? sharedDonorOutflowScales[scaleIndex - 1u]
                : firstCenterDonorOutflowScale;
            firstNorthDonorScale = (northIndex + 1u < kDomainDimension)
                ? sharedDonorOutflowScales[scaleIndex + kDualDonorScaleTileDimension]
                : firstCenterDonorOutflowScale;
            firstSouthDonorScale = (northIndex > 0u)
                ? sharedDonorOutflowScales[scaleIndex - kDualDonorScaleTileDimension]
                : firstCenterDonorOutflowScale;
        }
    }

    // Phase 1b: All 16x16 in-domain threads advance Substep k bit-identically into registers before overwriting
    // the shared stencil tile with the intermediate state.
    SurfaceCellState intermediateState = initialState;
    CompactStencilCell intermediateStencil = initialStencil;
    if (isInsideGlobalDomain) {
        const uint eastIndex = uint(globalEast);
        const uint northIndex = uint(globalNorth);
        const CompactStencilCell eastNeighbor = (eastIndex + 1u < kDomainDimension)
            ? loadSharedStencilCell(stencilIndex + 1u)
            : makeReflectiveBoundaryGhost(initialStencil, true);
        const CompactStencilCell westNeighbor = (eastIndex > 0u)
            ? loadSharedStencilCell(stencilIndex - 1u)
            : makeReflectiveBoundaryGhost(initialStencil, true);
        const CompactStencilCell northNeighbor = (northIndex + 1u < kDomainDimension)
            ? loadSharedStencilCell(stencilIndex + kDualTilePaddedDimension)
            : makeReflectiveBoundaryGhost(initialStencil, false);
        const CompactStencilCell southNeighbor = (northIndex > 0u)
            ? loadSharedStencilCell(stencilIndex - kDualTilePaddedDimension)
            : makeReflectiveBoundaryGhost(initialStencil, false);

        intermediateState = advanceSurfaceCellSubstep(
            initialState,
            initialStencil,
            eastNeighbor,
            westNeighbor,
            northNeighbor,
            southNeighbor,
            firstCenterDonorOutflowScale,
            firstEastDonorScale,
            firstWestDonorScale,
            firstNorthDonorScale,
            firstSouthDonorScale,
            inverseSpacing,
            stepSeconds,
            gravity,
            uniforms.physicsParameters.y,
            uniforms.physicsParameters.z,
            materialTable
        );
        intermediateStencil = packStencilCell(intermediateState);
    }
    GroupMemoryBarrierWithGroupSync();

    if (isInsideGlobalDomain) {
        sharedStencilKinematicsAndEnthalpy[stencilIndex] = intermediateStencil.kinematicsAndEnthalpy;
        sharedStencilThermodynamicsAndBedrock[stencilIndex] = intermediateStencil.thermodynamicsAndBedrock;
        if (hasPositiveStep && cellMayExceedPositivityBound(intermediateStencil, gravity, maximumSafeWaveSpeed)) {
            InterlockedOr(sharedSecondSubstepNeedsLimiter, 1u);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Phase 2a (workgroup-uniform slow path): Skip completely when all intermediate 16x16 cells satisfy CFL <= 0.499.
    float secondCenterDonorOutflowScale = 1.0;
    float secondEastDonorScale = 1.0;
    float secondWestDonorScale = 1.0;
    float secondNorthDonorScale = 1.0;
    float secondSouthDonorScale = 1.0;

    if (sharedSecondSubstepNeedsLimiter != 0u) {
        const bool isActiveSecondDonorScale =
            isInsideGlobalDomain &&
            ((localEast >= 2u && localEast <= 13u && localNorth >= 1u && localNorth <= 14u) ||
             (localNorth >= 2u && localNorth <= 13u && localEast >= 1u && localEast <= 14u));
        if (isActiveSecondDonorScale) {
            secondCenterDonorOutflowScale = evaluateSharedCellDonorOutflowScale(
                stencilEast, stencilNorth, globalEast, globalNorth, gravity, maximumTotalOutflowPerDepth
            );
            sharedDonorOutflowScales[scaleIndex] = secondCenterDonorOutflowScale;
        }
        GroupMemoryBarrierWithGroupSync();

        if (isInsideGlobalDomain &&
            localEast >= 2u && localEast <= 13u && localNorth >= 2u && localNorth <= 13u) {
            const uint eastIndex = uint(globalEast);
            const uint northIndex = uint(globalNorth);
            secondEastDonorScale = (eastIndex + 1u < kDomainDimension)
                ? sharedDonorOutflowScales[scaleIndex + 1u]
                : secondCenterDonorOutflowScale;
            secondWestDonorScale = (eastIndex > 0u)
                ? sharedDonorOutflowScales[scaleIndex - 1u]
                : secondCenterDonorOutflowScale;
            secondNorthDonorScale = (northIndex + 1u < kDomainDimension)
                ? sharedDonorOutflowScales[scaleIndex + kDualDonorScaleTileDimension]
                : secondCenterDonorOutflowScale;
            secondSouthDonorScale = (northIndex > 0u)
                ? sharedDonorOutflowScales[scaleIndex - kDualDonorScaleTileDimension]
                : secondCenterDonorOutflowScale;
        }
    }

    // Phase 2b: Inner 12x12 threads advance Substep k+1 from shared memory and commit once to VRAM.
    const bool isActiveSecondSubstep =
        isInsideGlobalDomain &&
        (localEast >= 2u && localEast <= 13u && localNorth >= 2u && localNorth <= 13u);
    if (!isActiveSecondSubstep) {
        return;
    }

    const uint eastIndex = uint(globalEast);
    const uint northIndex = uint(globalNorth);
    const CompactStencilCell secondEastNeighbor = (eastIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(stencilIndex + 1u)
        : makeReflectiveBoundaryGhost(intermediateStencil, true);
    const CompactStencilCell secondWestNeighbor = (eastIndex > 0u)
        ? loadSharedStencilCell(stencilIndex - 1u)
        : makeReflectiveBoundaryGhost(intermediateStencil, true);
    const CompactStencilCell secondNorthNeighbor = (northIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(stencilIndex + kDualTilePaddedDimension)
        : makeReflectiveBoundaryGhost(intermediateStencil, false);
    const CompactStencilCell secondSouthNeighbor = (northIndex > 0u)
        ? loadSharedStencilCell(stencilIndex - kDualTilePaddedDimension)
        : makeReflectiveBoundaryGhost(intermediateStencil, false);

    surfaceStatesOutput[cellFlatIndex] = advanceSurfaceCellSubstep(
        intermediateState,
        intermediateStencil,
        secondEastNeighbor,
        secondWestNeighbor,
        secondNorthNeighbor,
        secondSouthNeighbor,
        secondCenterDonorOutflowScale,
        secondEastDonorScale,
        secondWestDonorScale,
        secondNorthDonorScale,
        secondSouthDonorScale,
        inverseSpacing,
        stepSeconds,
        gravity,
        uniforms.physicsParameters.y,
        uniforms.physicsParameters.z,
        materialTable
    );
}
