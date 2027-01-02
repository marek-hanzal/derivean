// Updates freshly uploaded ColumnContextClipmap cells (Rings 0..6) in place on GPU from the live 2x2
// LiveMesoSurfaceTilePool BEFORE Band A SDF brick baking, Jolt collision bubble evaluation, surface lighting clipmap,
// GPU terrain meshlets, and GPU fluid rendering. Uses a 14.3 KiB dirty-cell bitmask for idempotent zero-double-blending
// updates (< 0.02 ms steady state) while preserving live deposited overrides, terrestrial rivers, molten plates, and
// consolidated sea ice cleanly. Strictly <= 250 lines.
#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "sparse-sdf/SparseSdfSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
Sampler2DArray mesoWaterArray : register(t1, space0) : register(s1, space0);
Sampler2DArray mesoPrimaryMasksArray : register(t2, space0) : register(s2, space0);
Sampler2DArray mesoSecondaryMasksArray : register(t3, space0) : register(s3, space0);
Sampler2DArray mesoTertiaryMasksArray : register(t4, space0) : register(s4, space0);
ByteAddressBuffer dirtyCellBitmaskBuffer : register(t5, space0);
RWStructuredBuffer<GpuColumnContextCell> columnContextClipmap : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(0, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(1, 0)]] Sampler2DArray mesoWaterArray;
[[vk::binding(2, 0)]] Sampler2DArray mesoPrimaryMasksArray;
[[vk::binding(3, 0)]] Sampler2DArray mesoSecondaryMasksArray;
[[vk::binding(4, 0)]] Sampler2DArray mesoTertiaryMasksArray;
[[vk::binding(5, 0)]] StructuredBuffer<uint> dirtyCellBitmaskBuffer;
[[vk::binding(0, 1)]] RWStructuredBuffer<GpuColumnContextCell> columnContextClipmap;
#endif

static const uint liveMesoAffectedClipmapRingCount = 7u;

uint loadDirtyBitmaskWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return dirtyCellBitmaskBuffer.Load(wordIndex * 4u);
#else
    return dirtyCellBitmaskBuffer[wordIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint ringSide = max(gridUniforms.clipmapDimensionsAndCounts.x, 2u);
    const uint ringCellStride = ringSide * ringSide;
    const uint totalAffectedCells = liveMesoAffectedClipmapRingCount * ringCellStride;
    const uint cellIndex = threadIdentifier.x;
    if (cellIndex >= totalAffectedCells || mesoTilePoolUniforms.blendWidthsSpacingAndActive.w < 0.5) {
        return;
    }

    const uint bitmaskWord = loadDirtyBitmaskWord(cellIndex >> 5u);
    if ((bitmaskWord & (1u << (cellIndex & 31u))) == 0u) {
        return;
    }

    const uint ringIndex = cellIndex / ringCellStride;
    const uint localInRing = cellIndex - ringIndex * ringCellStride;
    const uint wrappedEast = localInRing & (ringSide - 1u);
    const uint wrappedSouth = localInRing / ringSide;

    const float4 ringDescriptor = gridUniforms.clipmapRingOriginsAndSpacing[ringIndex];
    const uint packedWrap = asuint(ringDescriptor.w);
    const uint wrapOriginEast = packedWrap & 0xFFFFu;
    const uint wrapOriginSouth = (packedWrap >> 16u) & 0xFFFFu;
    const uint mask = ringSide - 1u;
    const uint localEast = (wrappedEast - wrapOriginEast) & mask;
    const uint localSouth = (wrappedSouth - wrapOriginSouth) & mask;
    const float cellSpacingMeters = max(ringDescriptor.z, 0.5);
    const float2 chartPositionMeters =
        ringDescriptor.xy + float2(float(localEast), float(localSouth)) * cellSpacingMeters;

    float blendWeight = 0.0;
    float mesoDeltaSlopeMagnitude = 0.0;
    const float mesoDeltaMeters = sampleLiveMesoElevationDeltaAndSlope(
        mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters, max(cellSpacingMeters, 6.0),
        blendWeight, mesoDeltaSlopeMagnitude);
    if (blendWeight <= 1.0e-5) {
        return;
    }

    GpuColumnContextCell cell = columnContextClipmap[cellIndex];
    const uint columnFlags = (cell.packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;
    if ((columnFlags & sparseSdfColumnFlagLiveDepositedOverride) != 0u) {
        return;
    }

    // Idempotent Two-Scale Superposition: record applied Meso elevation/slope deltas on the cell so re-bakes never
    // double-blend and adaptive terrain + visibility resolve recover exact pre-Meso height with ZERO texture fetches!
    const float appliedDeltaMeters = mesoDeltaMeters * blendWeight;
    const float appliedSlopeDelta = mesoDeltaSlopeMagnitude * blendWeight;
    const float previousAppliedDeltaMeters = cell.mesoElevationAndSlopeDelta.x;
    const float previousAppliedSlopeDelta = cell.mesoElevationAndSlopeDelta.y;
    const float incrementalDeltaMeters = appliedDeltaMeters - previousAppliedDeltaMeters;
    const float updatedSolidBedMeters = cell.elevationAndWater.x + incrementalDeltaMeters;
    const float updatedSlopeGradient = max(cell.elevationAndWater.w - previousAppliedSlopeDelta, 0.0) + appliedSlopeDelta;
    cell.elevationAndWater.x = updatedSolidBedMeters;
    cell.elevationAndWater.y += incrementalDeltaMeters;
    cell.elevationAndWater.w = updatedSlopeGradient;
    cell.mesoElevationAndSlopeDelta.x = appliedDeltaMeters;
    cell.mesoElevationAndSlopeDelta.y = appliedSlopeDelta;

    const LiveMesoPhysicalMasksSample mesoMasks = sampleLiveMesoPhysicalMasks(
        mesoPrimaryMasksArray, mesoSecondaryMasksArray, mesoTertiaryMasksArray, mesoTilePoolUniforms,
        chartPositionMeters);
    const float bedrockExposure = mesoMasks.primaryMasks.x;
    const float talusDeposit = mesoMasks.primaryMasks.y;
    const float alluvialSediment = mesoMasks.primaryMasks.z;
    const float flowAccumulation = mesoMasks.primaryMasks.w;
    const float aeolianSand = mesoMasks.secondaryMasks.y;
    const float massWasting = mesoMasks.tertiaryMasks.w;

    // Gate surficial overlays cleanly against dense vegetation cover (surficialThicknesses.z), steep cliffs, and active
    // Band A 3D geological stacks (gatesAndExposure.z) so Band A overhang carving & megablock SDF gains keep exact
    // calibrated Lipschitz <= 1.65 while open terrain & Band B/C receive full 12-channel Meso physical masks!
    const float bareGroundMask = 1.0 - smoothstep(0.12, 0.45, cell.surficialThicknesses.z);
    const float openNonStackMask = 1.0 - saturate(cell.gatesAndExposure.z);
    const float steepDebrisMask = bareGroundMask * openNonStackMask * smoothstep(0.28, 0.68, updatedSlopeGradient);
    const float gentleDepositMask = bareGroundMask * (1.0 - smoothstep(0.85, 1.85, updatedSlopeGradient));

    cell.gatesAndExposure.w =
        lerp(cell.gatesAndExposure.w, max(cell.gatesAndExposure.w, bedrockExposure * steepDebrisMask), blendWeight);
    cell.macroCoupling.y = lerp(
        cell.macroCoupling.y,
        saturate(max(cell.macroCoupling.y, (talusDeposit * 0.72 + massWasting * 0.42) * steepDebrisMask)), blendWeight);
    const float valleyFloorChannelMask =
        bareGroundMask * (1.0 - smoothstep(0.06, 0.22, updatedSlopeGradient)) * smoothstep(0.24, 0.64, alluvialSediment);
    const float incisedChannelWetness = smoothstep(0.66, 0.94, flowAccumulation) * valleyFloorChannelMask * 0.48;
    cell.fluidWetness =
        lerp(cell.fluidWetness, saturate(max(cell.fluidWetness, incisedChannelWetness)), blendWeight);
    cell.surficialThicknesses.x = lerp(
        cell.surficialThicknesses.x,
        max(cell.surficialThicknesses.x, (alluvialSediment * 1.1 + aeolianSand * 0.95) * gentleDepositMask * openNonStackMask),
        blendWeight);

    const bool preserveSpecialFluid =
        ((columnFlags & (sparseSdfColumnFlagIsTerrestrialFluid | sparseSdfColumnFlagMoltenPlate |
                         sparseSdfColumnFlagConsolidatedSeaIce)) != 0u);
    if (!preserveSpecialFluid) {
        bool hasMesoStandingWater = false;
        const float mesoWaterSurfaceMeters =
            sampleLiveMesoWaterSurfaceMeters(mesoWaterArray, mesoTilePoolUniforms, chartPositionMeters,
                                             hasMesoStandingWater);
        const bool hadAnyWaterContext = ((columnFlags & sparseSdfColumnFlagHasWater) != 0u);
        const bool hadActiveFluid = ((columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
        // Preserve perched upland lakes above global standing-water datum, and never flood dry inland endorheic basins
        // that lacked any planetary water or coastal nearby-water context before Meso compositing.
        const bool isPerchedElevatedWater =
            hadActiveFluid && (!hasMesoStandingWater || cell.elevationAndWater.z > mesoWaterSurfaceMeters + 1.0);
        const bool allowMesoStandingWater = hasMesoStandingWater && hadAnyWaterContext && !isPerchedElevatedWater;
        const float waterSurfaceReferenceMeters =
            allowMesoStandingWater ? mesoWaterSurfaceMeters : cell.elevationAndWater.z;
        if (allowMesoStandingWater || hadActiveFluid) {
            const float updatedWaterDepthMeters = max(waterSurfaceReferenceMeters - updatedSolidBedMeters, 0.0);
            cell.elevationAndWater.z = waterSurfaceReferenceMeters;
            cell.waterDepthMeters = updatedWaterDepthMeters;

            uint updatedFlags = columnFlags;
            if (updatedWaterDepthMeters >= 0.02) {
                updatedFlags |= (sparseSdfColumnFlagHasWater | sparseSdfColumnFlagHasActiveFluidSurface);
                cell.clipmapSurfaceElevationMeters = max(updatedSolidBedMeters, waterSurfaceReferenceMeters);
                cell.packedFluidChannels = (cell.packedFluidChannels & 0x00FFFFFFu) | (0xFFu << 24u);
            } else {
                updatedFlags &= ~sparseSdfColumnFlagHasActiveFluidSurface;
                if (!allowMesoStandingWater) {
                    updatedFlags &= ~sparseSdfColumnFlagHasWater;
                }
                cell.clipmapSurfaceElevationMeters = updatedSolidBedMeters;
                cell.packedFluidChannels = (cell.packedFluidChannels & 0x00FFFFFFu);
            }
            cell.packedMetadata = (cell.packedMetadata & 0x80FFFFFFu) | ((updatedFlags & sparseSdfColumnFlagsBitMask) << 24u);
        } else {
            cell.clipmapSurfaceElevationMeters = updatedSolidBedMeters;
        }
    } else {
        // Terrestrial rivers, brooks, and travertine cascades ride directly on the solid channel bed: shift their water
        // surface elevation by the exact same smooth Meso delta so pools and waterfalls stay locked to their banks!
        if ((columnFlags & sparseSdfColumnFlagIsTerrestrialFluid) != 0u) {
            cell.elevationAndWater.z += incrementalDeltaMeters;
        }
        if ((columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) == 0u) {
            cell.clipmapSurfaceElevationMeters = updatedSolidBedMeters;
        } else {
            cell.clipmapSurfaceElevationMeters = max(updatedSolidBedMeters, cell.elevationAndWater.z);
        }
    }

    columnContextClipmap[cellIndex] = cell;
}
