// Unified Day-Time seasonal & diurnal temperature cycle optics shared across Band A Sparse SDF and Band B/C GPU
// Terrain Meshlets. Strictly consumes CPU-authoritative thermal offsets from PlanetSurfaceUniforms (zero per-material
// branches, zero named geological entities).
#pragma once

#include "planet-surface/SurfaceThermalCycleFluid.slang"
#include "sparse-sdf/SparseSdfSharedTypes.slang"
#include "sparse-sdf/VolumeStackMantleOptics.slang"

// Shifts column temperature by the CPU-authoritative seasonal offset prior to surficial mantle evaluation so warm
// seasons cleanly thaw annual-mean valley snow back to underlying stratigraphic rock, soil, and canopy cover.
GpuColumnContextCell applyDayTimeSeasonalTemperatureToColumnContext(GpuColumnContextCell columnContext,
                                                                    PlanetSurfaceUniforms surfaceUniforms) {
    if (surfaceUniforms.surfaceThermalCycleCryosphere.w <= 0.5) {
        return columnContext;
    }
    const uint columnFlags = (columnContext.packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;
    const float nonMoltenGate = evaluateThermalCycleNonMoltenGate(
        columnFlags, sparseSdfColumnFlagMoltenPlate, columnContext.tectonicAndClimate.z);
    columnContext.tectonicAndClimate.z =
        max(columnContext.tectonicAndClimate.z + surfaceUniforms.surfaceThermalCycleOffsetsKelvin.x * nonMoltenGate,
            2.725);
    return columnContext;
}

// Evaluates instantaneous Day-Time skin temperature with elevation lapse cooling, advances moisture-gated winter
// seasonal snowlines using the uniform snow/firn optical row, and applies cold-skin nocturnal hoarfrost/rime.
float applyDayTimeThermalCycleToSurficialMantle(SparseSdfGridUniforms grid, PlanetSurfaceUniforms surfaceUniforms,
                                                float3 hitChartPointMeters, float3 surfaceNormalChartUnit,
                                                GpuColumnContextCell baseColumnContext,
                                                float overheadPrecipitationExposureFraction,
                                                inout SurficialMantleResult mantleResultInOut) {
    const float lapseRateKelvinPerMeter = max(grid.activeBrickVerticalBoundsAndLapseRate.w, 0.0);
    const float baseLocalTemperatureKelvin = max(
        baseColumnContext.tectonicAndClimate.z -
            lapseRateKelvinPerMeter * (hitChartPointMeters.y - baseColumnContext.elevationAndWater.y),
        50.0);
    if (surfaceUniforms.surfaceThermalCycleCryosphere.w <= 0.5) {
        return baseLocalTemperatureKelvin;
    }
    const uint columnFlags = (baseColumnContext.packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;
    const float nonMoltenGate =
        evaluateThermalCycleNonMoltenGate(columnFlags, sparseSdfColumnFlagMoltenPlate, baseLocalTemperatureKelvin);
    const float seasonalOffsetKelvin = surfaceUniforms.surfaceThermalCycleOffsetsKelvin.x * nonMoltenGate;
    const float diurnalOffsetKelvin = surfaceUniforms.surfaceThermalCycleOffsetsKelvin.y * nonMoltenGate;
    const float seasonalTemperatureKelvin = max(baseLocalTemperatureKelvin + seasonalOffsetKelvin, 2.725);
    const float instantaneousTemperatureKelvin = max(seasonalTemperatureKelvin + diurnalOffsetKelvin, 2.725);

    const float dryGroundGate = (1.0 - saturate(baseColumnContext.macroCoupling.x)) * nonMoltenGate;
    const float overheadShelterGate = saturate(overheadPrecipitationExposureFraction);
    const float moistureSupply = saturate(surfaceUniforms.surfaceThermalCycleCryosphere.x) * overheadShelterGate;
    const float upwardCosine = saturate(surfaceNormalChartUnit.y);
    const float slopeTangent =
        upwardCosine > 0.08 ? (sqrt(max(1.0 - upwardCosine * upwardCosine, 0.0)) / upwardCosine) : 12.0;

    if (seasonalOffsetKelvin < -0.5 && moistureSupply > 1.0e-3 && dryGroundGate > 1.0e-3) {
        const float snowlinePatchKelvin =
            1.8 * evaluateExactWorldLockedNoiseSigned(grid, hitChartPointMeters, 28.0, 0x747A534Eu);
        const float winterColdMask = 1.0 - smoothstep(269.5, 274.5, seasonalTemperatureKelvin + snowlinePatchKelvin);
        const float seasonalCoolingWeight = smoothstep(0.5, 6.0, -seasonalOffsetKelvin);
        const float slopeRetention = 1.0 - smoothstep(0.68, 1.38, slopeTangent);
        const float winterSnowCover =
            saturate(winterColdMask * moistureSupply * slopeRetention * dryGroundGate * seasonalCoolingWeight);
        if (winterSnowCover > mantleResultInOut.snowIceCover + 0.01) {
            const SurfaceMatterOpticalRow snowRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSnowFirn);
            const float additionalSnowBlend =
                saturate((winterSnowCover - mantleResultInOut.snowIceCover) /
                         max(1.0 - mantleResultInOut.snowIceCover, 0.05));
            mantleResultInOut.linearAlbedoRgb =
                lerp(mantleResultInOut.linearAlbedoRgb, snowRow.primaryLinearAlbedoRgb, additionalSnowBlend);
            mantleResultInOut.roughness =
                lerp(mantleResultInOut.roughness, snowRow.primaryRoughness, additionalSnowBlend);
            mantleResultInOut.wetness *= (1.0 - winterSnowCover);
            mantleResultInOut.snowIceCover = max(mantleResultInOut.snowIceCover, winterSnowCover);
            applySurficialOverlayMatterClassTransition(
                winterSnowCover, surfaceMatterClassSnowFirn, mantleResultInOut.primaryMatterClass,
                mantleResultInOut.secondaryMatterClass, mantleResultInOut.secondaryMatterBlend);
        }
    }

    const float surfaceFrostPotential =
        saturate(surfaceUniforms.surfaceThermalCycleCryosphere.y) * overheadShelterGate;
    if (surfaceFrostPotential > 1.0e-3 && dryGroundGate > 1.0e-3 && mantleResultInOut.snowIceCover < 0.85) {
        const float localFrostColdGate = 1.0 - smoothstep(269.15, 273.65, instantaneousTemperatureKelvin);
        const float upwardExposure = smoothstep(0.35, 0.85, upwardCosine);
        const float frostCover =
            saturate(surfaceFrostPotential * localFrostColdGate * upwardExposure * dryGroundGate * 0.42);
        if (frostCover > 1.0e-3) {
            const SurfaceMatterOpticalRow snowRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSnowFirn);
            mantleResultInOut.linearAlbedoRgb =
                lerp(mantleResultInOut.linearAlbedoRgb, snowRow.primaryLinearAlbedoRgb, frostCover * 0.65);
            mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, snowRow.primaryRoughness, frostCover * 0.50);
            mantleResultInOut.wetness *= (1.0 - frostCover);
            mantleResultInOut.snowIceCover = max(mantleResultInOut.snowIceCover, frostCover * 0.70);
        }
    }
    return instantaneousTemperatureKelvin;
}
