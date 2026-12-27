// Multi-component sub-rift molten silicate convection, stretched viscoelastic cooling skin clots, billowing melt
// micro-normals, and tensile basalt hairline ember cracks driven strictly by Planck blackbody temperatures in
// Wien reciprocal-temperature space (Flynn & Mouginis-Mark 1992; Flynn et al. 1993; Hon et al. 1994; Planck 1901;
// docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

struct MagmaMoltenConvectionSample {
    float resolvedTemperatureKelvin;
    float3 moltenNormalTiltChart;
    float moltenRoughness;
    float moltenAlbedoScale;
};

static const float2 magmaConvectionUnitGradientsTwoDimensional[8] = {
    float2(1.0, 0.0),         float2(-1.0, 0.0),        float2(0.0, 1.0),         float2(0.0, -1.0),
    float2(0.7071068, 0.7071068), float2(-0.7071068, 0.7071068),
    float2(0.7071068, -0.7071068), float2(-0.7071068, -0.7071068),
};

float2 sampleMagmaConvectionGradientTwoDimensional(uint2 latticeCell, uint seedSalt) {
    return magmaConvectionUnitGradientsTwoDimensional[surfaceGrainHashBits(uint3(latticeCell.x, seedSalt, latticeCell.y)) & 7u];
}

// Fast 4-corner rebase-invariant C2-continuous 2D quintic gradient noise with analytic horizontal derivatives.
float3 evaluateRebaseInvariantConvectionOctaveTwoDimensional(uint2 biasedVoxelCell, float2 voxelFraction, uint numerator,
                                                             uint shiftBits, uint2 cellSalt, uint hashSalt) {
    const uint remainderMask = (1u << shiftBits) - 1u;
    const float inverseDenominator = 1.0 / float(1u << shiftBits);
    const uint2 quotient = biasedVoxelCell >> shiftBits;
    const uint2 remainder = biasedVoxelCell & remainderMask;
    const uint2 scaledRemainder = remainder * numerator;
    const uint2 baseCell = quotient * numerator + (scaledRemainder >> shiftBits) + cellSalt;
    const float2 cellOffset = float2(scaledRemainder & remainderMask) * inverseDenominator +
                              voxelFraction * (float(numerator) * inverseDenominator);

    const float2 offsetFloor = floor(cellOffset);
    const uint2 origin = baseCell + asuint(int2(offsetFloor));
    const float2 localFraction = cellOffset - offsetFloor;

    const float2 gradient00 = sampleMagmaConvectionGradientTwoDimensional(origin, hashSalt);
    const float2 gradient10 = sampleMagmaConvectionGradientTwoDimensional(origin + uint2(1u, 0u), hashSalt);
    const float2 gradient01 = sampleMagmaConvectionGradientTwoDimensional(origin + uint2(0u, 1u), hashSalt);
    const float2 gradient11 = sampleMagmaConvectionGradientTwoDimensional(origin + uint2(1u, 1u), hashSalt);

    const float dot00 = dot(gradient00, localFraction);
    const float dot10 = dot(gradient10, localFraction - float2(1.0, 0.0));
    const float dot01 = dot(gradient01, localFraction - float2(0.0, 1.0));
    const float dot11 = dot(gradient11, localFraction - float2(1.0, 1.0));

    const float2 fade = localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float2 fadeDerivative = 30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);

    const float termX = dot10 - dot00;
    const float termZ = dot01 - dot00;
    const float termXZ = dot00 - dot10 - dot01 + dot11;
    const float value = dot00 + termX * fade.x + termZ * fade.y + termXZ * fade.x * fade.y;
    const float2 interpolatedGradient =
        lerp(lerp(gradient00, gradient10, fade.x), lerp(gradient01, gradient11, fade.x), fade.y);
    const float2 derivative = interpolatedGradient + fadeDerivative * float2(termX + termXZ * fade.y, termZ + termXZ * fade.x);
    return float3(value, derivative);
}

// Shifts blackbody temperature in Wien reciprocal-temperature space (1 / T) so incandescent contrast between blazing
// upwelling veins, fiery orange melt, and crimson/charred cooling clots stays physically consistent across 1,500..2,400 K.
float shiftMagmaTemperatureInWienSpace(float referenceTemperatureKelvin, float deltaInverseKelvin,
                                       float minimumTemperatureKelvin, float maximumTemperatureKelvin) {
    const float inverseTarget = (1.0 / max(referenceTemperatureKelvin, 300.0)) + deltaInverseKelvin;
    const float shiftedKelvin = inverseTarget > 1.0e-5 ? (1.0 / inverseTarget) : maximumTemperatureKelvin;
    return clamp(shiftedKelvin, minimumTemperatureKelvin, maximumTemperatureKelvin);
}

MagmaMoltenConvectionSample evaluateMagmaMoltenConvection(
    float3 voxelCoordinates, uint2 originCells, uint cellsPerMeterUnsigned, float elapsedSeconds,
    float visibilityFootprintMeters, float eyeDistanceMeters, float liquidExposure, float riftCoreDepth,
    float solidCrustMask, float nearestFissureClearMeters, float slabAgeUnit, float fracturedRockHeight,
    float fracturedRockCavity, float incandescentRiftKelvin, float bulkTemperatureKelvin, float crustFloorKelvin,
    float basePixelTemperatureKelvin, float meltoutFraction, float fineStochasticFade
) {
    MagmaMoltenConvectionSample result;
    result.resolvedTemperatureKelvin = basePixelTemperatureKelvin;
    result.moltenNormalTiltChart = float3(0.0, 0.0, 0.0);
    result.moltenRoughness = 0.42;
    result.moltenAlbedoScale = 1.0;

    // Band-limit convective skin heterogeneity cleanly at mid/far distance so 125 m+ and orbital views preserve the
    // exact Wien photometric area-average luminance with zero shimmering or wasted warp ALU.
    const float convectionDetailFade =
        (1.0 - smoothstep(0.18, 1.10, visibilityFootprintMeters)) *
        (1.0 - smoothstep(42.0, 125.0, eyeDistanceMeters));
    if (convectionDetailFade <= 1.0e-3) {
        return result;
    }

    const float moltenWeight = saturate(max(smoothstep(0.05, 0.50, liquidExposure), meltoutFraction));
    float resolvedTemperatureKelvin = basePixelTemperatureKelvin;
    if (moltenWeight > 1.0e-3) {
        const float cellsPerMeter = float(max(cellsPerMeterUnsigned, 1u));
        const float driftPhase = elapsedSeconds * 0.11;
        const float2 advectedHorizontal =
            voxelCoordinates.xz + float2(driftPhase * cellsPerMeter, -0.58 * driftPhase * cellsPerMeter);
        const float2 baseFloor = floor(advectedHorizontal);
        const float2 baseFraction = advectedHorizontal - baseFloor;
        const uint2 biasedCell = asuint(int2(baseFloor)) + originCells + uint2(0x40000000u, 0x40000000u);

        // Broad viscous convection domes (~2.9 m) shear stretched viscoelastic skin filaments (~0.62 m) via
        // divergence-free 2D curl advection (incompressible viscous lava eddies without concentric gradient-warp rings).
        const float3 broadEddy = evaluateRebaseInvariantConvectionOctaveTwoDimensional(
            biasedCell, baseFraction, 11u, 7u, uint2(419u, 157u), 733u);
        const float2 curlAdvectionOffset = float2(broadEddy.z, -broadEddy.y) * (0.62 * cellsPerMeter);
        const float2 warpedHorizontal = advectedHorizontal + curlAdvectionOffset;
        const float2 warpedFloor = floor(warpedHorizontal);
        const float2 warpedFraction = warpedHorizontal - warpedFloor;
        const uint2 warpedCell = asuint(int2(warpedFloor)) + originCells + uint2(0x40000000u, 0x40000000u);

        const float3 filamentSample = evaluateRebaseInvariantConvectionOctaveTwoDimensional(
            warpedCell, warpedFraction, 13u, 5u, uint2(881u, 607u), 271u);
        float3 fineRipple = float3(0.0, 0.0, 0.0);
        if (fineStochasticFade > 0.04) {
            fineRipple = evaluateRebaseInvariantConvectionOctaveTwoDimensional(
                warpedCell, warpedFraction, 13u, 4u, uint2(313u, 977u), 541u);
        }

        // Three-component basaltic lava thermal partitioning (Flynn & Mouginis-Mark 1992; Flynn et al. 1993):
        // 1) Razor-bright tearing upwelling core seams punching into linear-HDR optical bloom (-5.4e-5 K^-1 -> ~3.6x radiance)
        // 2) Saturated fiery molten orange-amber body (+4.2e-5 K^-1 -> deep volcanic fire)
        // 3) Rapidly chilling crimson boundary zones & dark glossy viscoelastic ropy skin clots (+1.2e-4..+2.7e-4 K^-1).
        const float primaryVein = pow(saturate(1.0 - abs(filamentSample.x * 1.45 + 0.22 * fineRipple.x)), 4.6);
        const float secondaryVein = pow(saturate(1.0 - abs(broadEddy.x * 1.50 - 0.28 * filamentSample.x)), 5.4);
        const float upwellingVein = saturate(max(primaryVein, 0.72 * secondaryVein));

        const float coreExposure = max(riftCoreDepth, meltoutFraction);
        const float marginChill = 1.0 - smoothstep(0.05, 0.75, coreExposure);
        const float rawClotField = 0.58 * broadEddy.x + 0.42 * filamentSample.x + 0.14 * fineRipple.x;
        const float skinClotMask =
            smoothstep(-0.02 - 0.22 * marginChill, 0.44 - 0.10 * marginChill, rawClotField) *
            (1.0 - 0.94 * upwellingVein);
        const float charredClotCore =
            smoothstep(0.24 - 0.12 * marginChill, 0.58 - 0.06 * marginChill, rawClotField) *
            (1.0 - 0.97 * upwellingVein);

        const float bodyOrangeShift = 4.2e-5 * (1.0 - upwellingVein);
        const float marginCrimsonShift = (8.2e-5 + 6.5e-5 * marginChill) * marginChill * (1.0 - 0.82 * upwellingVein);
        const float skinClotShift = (1.20e-4 * skinClotMask + 1.45e-4 * charredClotCore);
        const float upwellingCoreShift = -5.4e-5 * upwellingVein * (0.48 + 0.52 * coreExposure);
        const float totalInverseShift = bodyOrangeShift + marginCrimsonShift + skinClotShift + upwellingCoreShift;

        const float maximumUpwellingKelvin = bulkTemperatureKelvin + min(bulkTemperatureKelvin * 0.12, 235.0);
        const float convectiveTargetKelvin = shiftMagmaTemperatureInWienSpace(
            basePixelTemperatureKelvin, totalInverseShift, crustFloorKelvin, maximumUpwellingKelvin);

        const float meltModulationWeight = moltenWeight * convectionDetailFade;
        resolvedTemperatureKelvin = lerp(basePixelTemperatureKelvin, convectiveTargetKelvin, meltModulationWeight);

        // Viscous convective surface ripples & stretched ropy pahoehoe skin ridges catch real glossy specular glints.
        const float2 rawRippleGradient =
            (broadEddy.yz * 0.24 + filamentSample.yz * 0.36 + fineRipple.yz * (0.28 * fineStochasticFade)) *
            (0.55 + 0.75 * skinClotMask) * (1.0 - 0.45 * marginChill);
        result.moltenNormalTiltChart = float3(-rawRippleGradient.x, 0.0, -rawRippleGradient.y) * meltModulationWeight;
        // Quenched basaltic glass clots are glossy (roughness ~0.18), active liquid melt is viscous (~0.34).
        result.moltenRoughness = lerp(0.34, 0.18, skinClotMask * convectionDetailFade);
        result.moltenAlbedoScale = lerp(1.0, 0.52, skinClotMask * meltModulationWeight);
    }

    // Glowing cherry-orange hairline embers peeking down inside deep fractured basalt grooves near hot rifts.
    if (solidCrustMask > 0.15 && fineStochasticFade > 0.04 && nearestFissureClearMeters < 2.8) {
        const float deepCrackGroove =
            (1.0 - smoothstep(0.10, 0.36, fracturedRockHeight)) *
            (1.0 - smoothstep(0.38, 0.78, fracturedRockCavity));
        const float riftProximity = 1.0 - smoothstep(0.08, 2.6, nearestFissureClearMeters);
        const float youngThinCrust = 1.0 - smoothstep(0.28, 0.72, slabAgeUnit);
        const float emberMask =
            smoothstep(0.12, 0.52, deepCrackGroove) * max(riftProximity, 0.45 * youngThinCrust) *
            solidCrustMask * fineStochasticFade * convectionDetailFade;
        if (emberMask > 1.0e-3) {
            const float emberInverseShift = lerp(4.2e-4, 8.8e-5, saturate(emberMask * 1.35));
            const float emberKelvin = shiftMagmaTemperatureInWienSpace(
                incandescentRiftKelvin, emberInverseShift, crustFloorKelvin, incandescentRiftKelvin);
            resolvedTemperatureKelvin = lerp(
                resolvedTemperatureKelvin, max(resolvedTemperatureKelvin, emberKelvin), smoothstep(0.0, 0.22, emberMask));
        }
    }

    result.resolvedTemperatureKelvin = resolvedTemperatureKelvin;
    return result;
}
