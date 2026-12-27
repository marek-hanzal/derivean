// Planet-fixed 3D double-pre-split sub-rift molten convective heterogeneity, stretched viscoelastic cooling skin
// clots, billowing melt micro-normals, and smooth tensile basalt hairline ember cracks.
// Strictly bounded by authoritative bulkTemperatureKelvin (zero super-bulk shader heating), blended in 555 nm Wien
// linear radiance space so near and far radiance averages match, and invariant under alignTerrainChart reanchoring.
// Physical motivation: multi-component lava-lake radiative mixing (Flynn & Mouginis-Mark 1992; Flynn et al. 1993);
// procedural curl-advection masks, drift speed (0.11 m/s), and reciprocal-temperature offsets are calibrated sub-grid
// approximations documented in docs/credits.md.
#pragma once

#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"

struct MagmaMoltenConvectionSample {
    float resolvedTemperatureKelvin;
    float3 moltenNormalTiltChart;
    float moltenRoughness;
    float moltenAlbedoScale;
};

// Planet-fixed 3D quintic gradient noise anchored on double-pre-split scale origin coordinates so alignTerrainChart
// reanchors and basis rotations preserve exact millimeter-scale phase at Earth radius.
float4 evaluatePlanetFixedConvectionOctaveThreeDimensional(
    int3 anchorCell, float3 anchorFraction, float3 deltaWorldMeters, float inversePeriod, uint3 seedSalt
) {
    const float3 shifted = anchorFraction + deltaWorldMeters * inversePeriod;
    const float3 deltaFloor = floor(shifted);
    const uint3 baseCell = asuint(anchorCell + int3(deltaFloor)) + seedSalt;
    const float3 localFraction = shifted - deltaFloor;
    return evaluateQuinticGradientNoiseThreeDimensional(baseCell, localFraction);
}

// Shifts blackbody temperature in Wien reciprocal-temperature space (1 / T) strictly bounded <= bulkTemperatureKelvin.
float shiftMagmaTemperatureInWienSpace(float referenceTemperatureKelvin, float deltaInverseKelvin,
                                       float minimumTemperatureKelvin, float maximumTemperatureKelvin) {
    const float inverseTarget = (1.0 / max(referenceTemperatureKelvin, 300.0)) + deltaInverseKelvin;
    const float shiftedKelvin = inverseTarget > 1.0e-5 ? (1.0 / inverseTarget) : maximumTemperatureKelvin;
    return clamp(shiftedKelvin, minimumTemperatureKelvin, maximumTemperatureKelvin);
}

// Blends two blackbody temperatures in 555 nm Wien linear radiance space (c_2 / 555 nm ~ 26,000 K) so fading out
// sub-grid convective contrast preserves the exact area-averaged linear radiance across all camera distances.
float blendBlackbodyTemperatureInWienRadiance(float baseKelvin, float targetKelvin, float blendWeight,
                                              float minimumKelvin, float maximumKelvin) {
    const float wienConstantKelvin = 26000.0;
    const float safeBase = max(baseKelvin, 1.0);
    const float safeTarget = max(targetKelvin, 1.0);
    const float referenceKelvin = max(safeBase, safeTarget);
    const float relativeBase = exp(max(wienConstantKelvin * (1.0 / referenceKelvin - 1.0 / safeBase), -60.0));
    const float relativeTarget = exp(max(wienConstantKelvin * (1.0 / referenceKelvin - 1.0 / safeTarget), -60.0));
    const float blendedRelative = clamp(lerp(relativeBase, relativeTarget, saturate(blendWeight)), 1.0e-12, 1.0);
    const float denominator = 1.0 - (referenceKelvin * log(blendedRelative)) / wienConstantKelvin;
    return denominator > 1.0e-5 ? clamp(referenceKelvin / denominator, minimumKelvin, maximumKelvin) : minimumKelvin;
}

MagmaMoltenConvectionSample evaluateMagmaMoltenConvection(
    MagmaCrustScaleOriginUniforms fineScaleOrigin, float3 deltaWorldMeters, float3 chartEastWorld, float3 chartUpWorld,
    float3 chartSouthWorld, float3 radialUpUnit, float elapsedSeconds, float visibilityFootprintMeters,
    float eyeDistanceMeters, float liquidExposure, float riftCoreDepth, float solidCrustMask,
    float nearRiftEmberProximity, float slabAgeUnit, float fracturedRockHeight, float fracturedRockCavity,
    float incandescentRiftKelvin, float bulkTemperatureKelvin, float crustFloorKelvin, float basePixelTemperatureKelvin,
    float meltoutFraction, float fineStochasticFade
) {
    MagmaMoltenConvectionSample result;
    result.resolvedTemperatureKelvin = min(basePixelTemperatureKelvin, bulkTemperatureKelvin);
    result.moltenNormalTiltChart = float3(0.0, 0.0, 0.0);
    result.moltenRoughness = 0.42;
    result.moltenAlbedoScale = 1.0;

    // Band-limit convective skin heterogeneity cleanly at mid/far distance and dissolve completely during supercritical
    // meltout (2,600..3,200 K) where no viscoelastic solid basaltic skin can persist.
    const float convectionDetailFade =
        (1.0 - smoothstep(0.18, 0.95, visibilityFootprintMeters)) *
        (1.0 - smoothstep(38.0, 105.0, eyeDistanceMeters)) *
        (1.0 - meltoutFraction);
    if (convectionDetailFade <= 1.0e-3) {
        return result;
    }

    const float moltenWeight = saturate(smoothstep(0.05, 0.50, liquidExposure));
    float resolvedTemperatureKelvin = result.resolvedTemperatureKelvin;
    if (moltenWeight > 1.0e-3) {
        const float3 worldRadialUpUnit =
            normalize(radialUpUnit.x * chartEastWorld + radialUpUnit.y * chartUpWorld + radialUpUnit.z * chartSouthWorld);
        // Planet-fixed slow 3D drift (~0.11 m/s) with zero chart-basis dependence or polar singularity.
        const float3 worldDriftMeters = float3(0.085, 0.032, -0.064) * elapsedSeconds;
        const float3 advectedDeltaWorldMeters = deltaWorldMeters + worldDriftMeters;

        // Broad viscous convection domes (L = 2.415 m) shear stretched filaments (L = 0.525 m) via divergence-free
        // tangent curl advection in planet-fixed 3D world coordinates.
        const float4 broadEddy = evaluatePlanetFixedConvectionOctaveThreeDimensional(
            fineScaleOrigin.fineNoiseCellAndReserved.xyz, fineScaleOrigin.fineNoiseFractionAndInversePeriod.xyz,
            advectedDeltaWorldMeters, fineScaleOrigin.fineNoiseFractionAndInversePeriod.w, uint3(419u, 733u, 157u));
        const float3 curlAdvectionWorldMeters = cross(worldRadialUpUnit, broadEddy.yzw) * 0.58;
        const float3 warpedDeltaWorldMeters = advectedDeltaWorldMeters + curlAdvectionWorldMeters;

        const float4 filamentSample = evaluatePlanetFixedConvectionOctaveThreeDimensional(
            fineScaleOrigin.microNoiseCellAndReserved.xyz * 2, fineScaleOrigin.microNoiseFractionAndInversePeriod.xyz * 2.0,
            warpedDeltaWorldMeters, fineScaleOrigin.microNoiseFractionAndInversePeriod.w * 2.0, uint3(881u, 271u, 607u));
        const float fineRippleWeight = smoothstep(0.04, 0.26, fineStochasticFade);
        float4 fineRipple = float4(0.0, 0.0, 0.0, 0.0);
        if (fineRippleWeight > 1.0e-3) {
            fineRipple = evaluatePlanetFixedConvectionOctaveThreeDimensional(
                fineScaleOrigin.microNoiseCellAndReserved.xyz * 4,
                fineScaleOrigin.microNoiseFractionAndInversePeriod.xyz * 4.0, warpedDeltaWorldMeters,
                fineScaleOrigin.microNoiseFractionAndInversePeriod.w * 4.0, uint3(313u, 541u, 977u)) * fineRippleWeight;
        }

        // Three-component radiative thermal contrast strictly bounded <= bulkTemperatureKelvin:
        // 1) Exposed unchilled tearing core seams at bulkTemperatureKelvin (0.0 K^-1 shift, ~2.8x above rift mean)
        // 2) Active fiery molten orange body (+3.6e-5 K^-1 below bulk)
        // 3) Chilling crimson walls & dark glossy viscoelastic basaltic glass clots (+1.1e-4..+2.5e-4 K^-1 below bulk).
        const float primaryVein = pow(saturate(1.0 - abs(filamentSample.x * 1.45 + 0.22 * fineRipple.x)), 3.6);
        const float secondaryVein = pow(saturate(1.0 - abs(broadEddy.x * 1.45 - 0.28 * filamentSample.x)), 4.2);
        const float upwellingVein = saturate(max(primaryVein, 0.78 * secondaryVein));

        const float marginChill = 1.0 - smoothstep(0.05, 0.72, riftCoreDepth);
        const float rawClotField = 0.56 * broadEddy.x + 0.44 * filamentSample.x + 0.14 * fineRipple.x;
        const float skinClotMask =
            smoothstep(-0.02 - 0.20 * marginChill, 0.46 - 0.10 * marginChill, rawClotField) *
            (1.0 - 0.94 * upwellingVein);
        const float charredClotCore =
            smoothstep(0.24 - 0.10 * marginChill, 0.58 - 0.05 * marginChill, rawClotField) *
            (1.0 - 0.97 * upwellingVein);

        const float bodyOrangeShift = 3.6e-5 * (1.0 - upwellingVein);
        const float marginCrimsonShift = (7.0e-5 + 5.5e-5 * marginChill) * marginChill * (1.0 - 0.85 * upwellingVein);
        const float skinClotShift = 1.05e-4 * skinClotMask + 1.30e-4 * charredClotCore;
        const float totalInverseShift = max(bodyOrangeShift + marginCrimsonShift + skinClotShift, 0.0);
        // Scale local core peak from basePixelTemperatureKelvin up to bulkTemperatureKelvin strictly inside open rifts.
        const float localPeakKelvin = lerp(basePixelTemperatureKelvin, bulkTemperatureKelvin, riftCoreDepth);
        const float convectiveTargetKelvin = shiftMagmaTemperatureInWienSpace(
            localPeakKelvin, totalInverseShift, crustFloorKelvin, bulkTemperatureKelvin);

        const float meltModulationWeight = moltenWeight * convectionDetailFade;
        resolvedTemperatureKelvin = blendBlackbodyTemperatureInWienRadiance(
            basePixelTemperatureKelvin, convectiveTargetKelvin, meltModulationWeight, crustFloorKelvin,
            bulkTemperatureKelvin);

        const float3 worldRippleGradient =
            (broadEddy.yzw * 0.24 + filamentSample.yzw * 0.36 + fineRipple.yzw * 0.28) *
            (0.55 + 0.75 * skinClotMask) * (1.0 - 0.45 * marginChill);
        const float3 chartRippleGradient = float3(
            dot(worldRippleGradient, chartEastWorld),
            dot(worldRippleGradient, chartUpWorld),
            dot(worldRippleGradient, chartSouthWorld));
        result.moltenNormalTiltChart = -chartRippleGradient * meltModulationWeight;
        result.moltenRoughness = lerp(0.34, 0.18, skinClotMask * convectionDetailFade);
        result.moltenAlbedoScale = lerp(1.0, 0.52, skinClotMask * meltModulationWeight);
    }

    // Smoothly gated cherry-orange hairline embers peeking down inside deep fractured basalt grooves near hot rifts.
    const float crustEmberGate = smoothstep(0.15, 0.38, solidCrustMask);
    const float fineEmberGate = smoothstep(0.04, 0.24, fineStochasticFade);
    if (nearRiftEmberProximity > 1.0e-4 && crustEmberGate > 1.0e-4 && fineEmberGate > 1.0e-4) {
        const float deepCrackGroove =
            (1.0 - smoothstep(0.10, 0.36, fracturedRockHeight)) *
            (1.0 - smoothstep(0.38, 0.78, fracturedRockCavity));
        const float youngThinCrust = 1.0 - smoothstep(0.28, 0.72, slabAgeUnit);
        const float proximityGate = saturate(nearRiftEmberProximity * (1.0 + 0.35 * youngThinCrust));
        const float emberMask =
            smoothstep(0.12, 0.52, deepCrackGroove) * proximityGate * crustEmberGate * fineEmberGate * convectionDetailFade;
        if (emberMask > 1.0e-4) {
            const float emberInverseShift = lerp(4.2e-4, 7.2e-5, saturate(emberMask * 1.35));
            const float emberKelvin = shiftMagmaTemperatureInWienSpace(
                incandescentRiftKelvin, emberInverseShift, crustFloorKelvin, incandescentRiftKelvin);
            resolvedTemperatureKelvin = lerp(
                resolvedTemperatureKelvin, max(resolvedTemperatureKelvin, emberKelvin), smoothstep(0.0, 0.22, emberMask));
        }
    }

    result.resolvedTemperatureKelvin = min(resolvedTemperatureKelvin, bulkTemperatureKelvin);
    return result;
}
