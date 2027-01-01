// Slow world-locked surficial mantle modulators (talus scree, glacial crevasse warp, snow drift) shared across
// VolumeStack Pass 5 SDF evaluation and fast resolve paths (strictly <= 250 lines).
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct SurficialMantleSlowModulators {
    float4 screeRoughValueAndGradient;
    float4 iceWarpValueAndGradient;
    float4 icePatchValueAndGradient;
    float4 snowDriftValueAndGradient;
    float4 soilMicroReliefValueAndGradient;
    float mantleEdgeWarpSigned;
};

SurficialMantleSlowModulators makeDefaultSurficialMantleSlowModulators() {
    SurficialMantleSlowModulators modulators;
    modulators.screeRoughValueAndGradient = float4(0.70, 0.0, 0.0, 0.0);
    modulators.iceWarpValueAndGradient = float4(0.0, 0.0, 0.0, 0.0);
    modulators.icePatchValueAndGradient = float4(-1.0, 0.0, 0.0, 0.0);
    modulators.snowDriftValueAndGradient = float4(0.70, 0.0, 0.0, 0.0);
    modulators.soilMicroReliefValueAndGradient = float4(0.0, 0.0, 0.0, 0.0);
    modulators.mantleEdgeWarpSigned = 0.0;
    return modulators;
}

SurficialMantleSlowModulators evaluateSurficialMantleSlowModulators3D(SparseSdfGridUniforms grid,
                                                                      float3 chartPointMeters,
                                                                      GpuColumnContextCell columnContext,
                                                                      GpuGeologicalStackRecipe recipe,
                                                                      float bandACarvingEnvelope,
                                                                      bool computeGradients) {
    SurficialMantleSlowModulators modulators = makeDefaultSurficialMantleSlowModulators();

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float talusThickness =
        max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * saturate(recipe.pass4ColumnarCooling.x));
    if (talusThickness > 0.05 && stackWeight > 1.0e-3) {
        if (computeGradients) {
            const float4 screeRaw =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 3.4, 0xE5D6B7u);
            modulators.screeRoughValueAndGradient = float4(0.76 + 0.24 * screeRaw.x, 0.24 * screeRaw.yzw);
        } else {
            modulators.screeRoughValueAndGradient = float4(
                0.76 + 0.24 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 3.4, 0xE5D6B7u), 0.0, 0.0,
                0.0);
        }
    }

    const float temperatureKelvin = columnContext.tectonicAndClimate.z;
    const float iceMask = saturate(columnContext.macroCoupling.z);
    const float crevasseStrain = saturate(columnContext.macroCoupling.w);
    const float iceThickness = max(recipe.pass5Cryosphere.y, 0.0) * iceMask;
    const float crevasseAperture = max(recipe.pass5Cryosphere.z, 0.0) * crevasseStrain * bandACarvingEnvelope;
    if (iceThickness > 0.05 && temperatureKelvin < 276.0 && stackWeight > 1.0e-3 && crevasseAperture > 0.05) {
        if (computeGradients) {
            modulators.iceWarpValueAndGradient =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 24.0, 0xC4E5A1u) * 3.2;
            modulators.icePatchValueAndGradient =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 34.0, 0xD5F6B2u);
        } else {
            modulators.iceWarpValueAndGradient = float4(
                3.2 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 24.0, 0xC4E5A1u), 0.0, 0.0, 0.0);
            modulators.icePatchValueAndGradient = float4(
                evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 34.0, 0xD5F6B2u), 0.0, 0.0, 0.0);
        }
    }

    const float snowThickness =
        min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        if (computeGradients) {
            const float4 snowRaw =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 6.5, 0xF6E7C8u);
            modulators.snowDriftValueAndGradient = float4(0.70 + 0.30 * snowRaw.x, 0.30 * snowRaw.yzw);
        } else {
            modulators.snowDriftValueAndGradient = float4(
                0.70 + 0.30 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 6.5, 0xF6E7C8u), 0.0, 0.0,
                0.0);
        }
    }
    const float soilCapThickness =
        min(max(recipe.pass5Soil.y, 0.0), max(columnContext.surficialThicknesses.x, 0.0) + 0.25);
    if (soilCapThickness > 0.01 && stackWeight > 1.0e-3) {
        if (bandACarvingEnvelope > 1.0e-3) {
            if (computeGradients) {
                const float4 microPrimary =
                    evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 4.2, 0xA9C1D3u);
                const float4 microBroad =
                    evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 11.5, 0xB8D2E4u);
                modulators.soilMicroReliefValueAndGradient = microPrimary * 0.055 + microBroad * 0.065;
            } else {
                const float microPrimary = evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 4.2, 0xA9C1D3u);
                const float microBroad = evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 11.5, 0xB8D2E4u);
                modulators.soilMicroReliefValueAndGradient =
                    float4(microPrimary * 0.055 + microBroad * 0.065, 0.0, 0.0, 0.0);
            }
        }
        modulators.mantleEdgeWarpSigned =
            evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 19.0, 0xC7E3F5u) * 0.65 +
            evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 5.5, 0xD6F406u) * 0.35;
    }
    return modulators;
}

// Value-only slow surficial mantle modulators (zero analytical noise-gradient code linked into fast resolve shaders).
SurficialMantleSlowModulators evaluateSurficialMantleSlowValues3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                                  GpuColumnContextCell columnContext,
                                                                  GpuGeologicalStackRecipe recipe,
                                                                  float bandACarvingEnvelope) {
    SurficialMantleSlowModulators modulators = makeDefaultSurficialMantleSlowModulators();

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float fluidMask = saturate(columnContext.macroCoupling.x);
    const float talusThickness =
        max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * saturate(recipe.pass4ColumnarCooling.x));
    const float talusReposeTangent = max(recipe.pass4And5Talus.z, 0.35);
    const float talusActivity =
        max(smoothstep(0.16, 0.44, slopeGradient) *
                (1.0 - smoothstep(talusReposeTangent * 0.65, talusReposeTangent * 1.35, slopeGradient)) * 0.85,
            saturate(columnContext.macroCoupling.y)) *
        (1.0 - fluidMask);
    if (talusThickness > 0.05 && talusActivity > 0.02 && stackWeight > 1.0e-3) {
        modulators.screeRoughValueAndGradient.x =
            0.76 + 0.24 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 34, 0xE5D6B7u);
    }

    const float temperatureKelvin = columnContext.tectonicAndClimate.z;
    const float iceThickness = max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z);
    const float crevasseAperture =
        max(recipe.pass5Cryosphere.z, 0.0) * saturate(columnContext.macroCoupling.w) * bandACarvingEnvelope;
    if (iceThickness > 0.05 && temperatureKelvin < 276.0 && stackWeight > 1.0e-3 && crevasseAperture > 0.05) {
        modulators.iceWarpValueAndGradient.x =
            3.2 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 240, 0xC4E5A1u);
        modulators.icePatchValueAndGradient.x =
            evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 340, 0xD5F6B2u);
    }

    const float snowThickness =
        min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        modulators.snowDriftValueAndGradient.x =
            0.70 + 0.30 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 65, 0xF6E7C8u);
    }

    const float soilCapThickness =
        min(max(recipe.pass5Soil.y, 0.0), max(columnContext.surficialThicknesses.x, 0.0) + 0.25);
    if (soilCapThickness > 0.01 && stackWeight > 1.0e-3) {
        if (bandACarvingEnvelope > 1.0e-3) {
            const float microPrimary =
                evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 42, 0xA9C1D3u);
            const float microBroad =
                evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 115, 0xB8D2E4u);
            modulators.soilMicroReliefValueAndGradient.x = microPrimary * 0.055 + microBroad * 0.065;
        }
        modulators.mantleEdgeWarpSigned =
            evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 190, 0xC7E3F5u) * 0.65 +
            evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 55, 0xD6F406u) * 0.35;
    }
    return modulators;
}
