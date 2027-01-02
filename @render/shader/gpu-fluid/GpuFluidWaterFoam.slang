// Koepke (1984) rebase-invariant cellular breaking whitecap & shoreline surf foam, physically bounded wave-crest
// subsurface forward scattering, and marginal sea-ice pancake/brash floe masking for Pass 2 translucent fluids.
// References: Koepke (1984); Vlachos (2010); Pope & Fry (1997); Perovich (1996); Miche (1944) (docs/credits.md).
#pragma once

#include "gpu-fluid/GpuFluidFlowMap.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "world/SpectralWaterOptics.slang"

static const float3 fluidKoepkeWhitecapFoamAlbedoRgb = float3(0.53, 0.56, 0.58);

float evaluateFluidAdvectedCellularFoamSample(
    uint2 globalVoxelCell, float2 localVoxelFraction, uint voxelScaleShift,
    float metersPerVoxelCell, float2 shiftMetersChart, uint3 seedSalt
) {
    const uint cellMask = (1u << voxelScaleShift) - 1u;
    const float inverseScale = 1.0 / float(1u << voxelScaleShift);
    const float2 baseFraction = (float2(globalVoxelCell & cellMask) + localVoxelFraction) * inverseScale;
    const float2 shiftCycles = shiftMetersChart * (inverseScale / max(metersPerVoxelCell, 1.0e-4));
    const float2 shiftFloor = floor(shiftCycles);
    const float2 shiftedFraction = baseFraction - (shiftCycles - shiftFloor);
    const float2 fractionFloor = floor(shiftedFraction);
    const uint2 finalCell = (globalVoxelCell >> voxelScaleShift) - asuint(int2(shiftFloor)) +
                            asuint(int2(fractionFloor)) + seedSalt.xz;
    const float2 finalFraction = shiftedFraction - fractionFloor;
    return evaluateScalarValueNoiseTwoDimensional(finalCell, finalFraction, seedSalt.y);
}

void evaluateFluidFoamClusterSample(
    uint2 globalVoxelCell, float2 localVoxelFraction, float metersPerVoxelCell,
    float2 shiftMetersChart, float broadFoamWeight, float fineFoamWeight,
    out float foamClusterDensityOut, out float fineBubbleAlphaOut
) {
    const float broadSample = evaluateFluidAdvectedCellularFoamSample(
        globalVoxelCell, localVoxelFraction, 3u, metersPerVoxelCell, shiftMetersChart, uint3(431u, 197u, 619u));
    const float mediumSample = evaluateFluidAdvectedCellularFoamSample(
        globalVoxelCell, localVoxelFraction, 2u, metersPerVoxelCell, shiftMetersChart, uint3(257u, 461u, 733u));
    const float broadRaft = saturate(0.50 + 0.65 * broadSample);
    const float mediumPatch = saturate(0.50 + 0.65 * mediumSample);
    const float broadPattern = smoothstep(0.18, 0.88, broadRaft * 0.62 + mediumPatch * 0.38);
    foamClusterDensityOut = lerp(0.38, broadPattern, broadFoamWeight);
    const float broadLacingAlpha = lerp(0.84, 0.62 + 0.38 * broadPattern, broadFoamWeight);
    fineBubbleAlphaOut = 0.73 * broadLacingAlpha;
    if (fineFoamWeight > 1.0e-3) {
        const float fineSample = evaluateFluidAdvectedCellularFoamSample(
            globalVoxelCell, localVoxelFraction, 1u, metersPerVoxelCell, shiftMetersChart, uint3(83u, 313u, 547u));
        const float porousFroth = smoothstep(0.14, 0.86, saturate(0.50 + 0.65 * fineSample));
        foamClusterDensityOut = lerp(
            foamClusterDensityOut, saturate(broadPattern * (0.62 + 0.56 * porousFroth) + 0.14 * porousFroth),
            fineFoamWeight);
        fineBubbleAlphaOut = lerp(0.73, 0.46 + 0.54 * porousFroth, fineFoamWeight) * broadLacingAlpha;
    }
}

// Evaluates physical open-ocean whitecap breaking (steep crests) and depth-limited shoreline surf/swash foam.
float evaluateFluidBreakingWhitecapFraction(
    float verticalDisplacementMeters, float waveSteepnessSignal, float resolvedNormalTilt,
    float effectiveWaveHeightMeters, float resolvedDepthMeters, float localWaveExposure,
    float iceCoverFraction, float elapsedSeconds, float2 chartPositionMeters, float2 dominantWindChartUnit
) {
    const float openLiquidFactor = (1.0 - smoothstep(0.35, 0.80, iceCoverFraction)) * saturate(localWaveExposure);
    if (openLiquidFactor <= 1.0e-4 || effectiveWaveHeightMeters <= 0.12) {
        return 0.0;
    }

    // Open-ocean steep crest whitecaps (Miche 1944 / Monahan & O'Muircheartaigh 1980); shallow shoreline surf foam
    // is driven strictly by authoritative shallow-water breakingFoamFraction without fabricated coastal swash cheats.
    const float deepWaterGate = smoothstep(5.0, 12.0, resolvedDepthMeters);
    const float energyOnset = smoothstep(0.35, 1.80, effectiveWaveHeightMeters);
    const float normalizedCrest = verticalDisplacementMeters / max(0.36 * effectiveWaveHeightMeters, 0.14);
    const float crestHeightWeight = smoothstep(0.32, 1.08, normalizedCrest);
    const float steepnessWeight = smoothstep(0.12, 0.36, max(waveSteepnessSignal, resolvedNormalTilt * 0.85));
    const float openOceanWhitecap = energyOnset * crestHeightWeight * (0.45 + 0.55 * steepnessWeight) * deepWaterGate;

    return saturate(openOceanWhitecap * 0.88 * openLiquidFactor);
}

float evaluateArchetypeFluidCellularFoamCoverage(
    float breakingWhitecapFraction, uint3 surfaceGrid, float2 surfaceChartMeters, float metersPerVoxelCell,
    float eyeDistanceMeters, float elapsedSeconds, float2 flowAdvectionVelocityChart
) {
    if (breakingWhitecapFraction <= 1.0e-4) {
        return 0.0;
    }
    const float broadFoamWeight = 1.0 - smoothstep(140.0, 380.0, eyeDistanceMeters);
    const float fineFoamWeight = 1.0 - smoothstep(28.0, 95.0, eyeDistanceMeters);
    float foamClusterDensity = 0.38;
    float fineBubbleAlpha = 0.73 * 0.84;
    if (broadFoamWeight > 1.0e-3) {
        const float2 localVoxelCoordinates = surfaceChartMeters * max(float(surfaceGrid.z), 1.0);
        const float2 localVoxelFloor = floor(localVoxelCoordinates);
        const float2 localVoxelFraction = localVoxelCoordinates - localVoxelFloor;
        const uint2 globalVoxelCell =
            surfaceGrid.xy + asuint(int2(localVoxelFloor)) + uint2(0x40000000u, 0x40000000u);
        const float advectionSpeedMetersPerSecond = length(flowAdvectionVelocityChart);
        if (advectionSpeedMetersPerSecond > 0.08) {
            static const float foamFlowPeriodSeconds = 2.5;
            const VlachosDualPhaseFlowWeights phaseWeights =
                evaluateVlachosDualPhaseFlowWeights(elapsedSeconds, foamFlowPeriodSeconds);
            const float2 effectiveFlowVelocity =
                flowAdvectionVelocityChart * smoothstep(0.08, 0.16, advectionSpeedMetersPerSecond);
            float foamDensityZero = 0.38;
            float fineAlphaZero = 0.73 * 0.84;
            float foamDensityOne = 0.38;
            float fineAlphaOne = 0.73 * 0.84;
            evaluateFluidFoamClusterSample(
                globalVoxelCell, localVoxelFraction, metersPerVoxelCell,
                effectiveFlowVelocity * phaseWeights.timeOffsetZeroSeconds, broadFoamWeight, fineFoamWeight,
                foamDensityZero, fineAlphaZero);
            evaluateFluidFoamClusterSample(
                globalVoxelCell, localVoxelFraction, metersPerVoxelCell,
                effectiveFlowVelocity * phaseWeights.timeOffsetOneSeconds, broadFoamWeight, fineFoamWeight,
                foamDensityOne, fineAlphaOne);
            foamClusterDensity = lerp(foamDensityZero, foamDensityOne, phaseWeights.triangleBlendWeight);
            fineBubbleAlpha = lerp(fineAlphaZero, fineAlphaOne, phaseWeights.triangleBlendWeight);
        } else {
            evaluateFluidFoamClusterSample(
                globalVoxelCell, localVoxelFraction, metersPerVoxelCell, float2(0.0, 0.0), broadFoamWeight,
                fineFoamWeight, foamClusterDensity, fineBubbleAlpha);
        }
    }
    const float breakingThreshold = lerp(0.76, 0.28, breakingWhitecapFraction);
    const float thresholdHalfWidth = lerp(0.18, 0.24, breakingWhitecapFraction);
    const float farFieldFoamAttenuation = lerp(0.58, 1.0, broadFoamWeight);
    const float safeWhitecapFraction = max(breakingWhitecapFraction, 0.0);
    return saturate(
        (safeWhitecapFraction > 1.0e-5 ? pow(safeWhitecapFraction, 1.05) : 0.0) *
        smoothstep(breakingThreshold - thresholdHalfWidth, breakingThreshold + thresholdHalfWidth, foamClusterDensity) *
        fineBubbleAlpha * farFieldFoamAttenuation);
}

// Data-driven translucent subsurface sunlight scattering through raised wave crests (turquoise/cyan in pure water
// via Pope & Fry spectral red absorption, organically tracking vertex opticalAbsorptionRgb for any liquid fluid).
float3 evaluateWaveCrestSubsurfaceRadiance(
    float verticalDisplacementMeters, float effectiveWaveHeightMeters, float resolvedDepthMeters,
    float iceCoverFraction, float3 absorptionCoefficientPerMeter, float3 fluidNormalUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float3 directSolarIrradianceOverPiRgb, float3 diffuseSkyIrradianceRgb
) {
    if (effectiveWaveHeightMeters <= 0.08 || iceCoverFraction >= 0.95) {
        return float3(0.0, 0.0, 0.0);
    }
    const float normalizedCrest = verticalDisplacementMeters / max(0.35 * effectiveWaveHeightMeters, 0.14);
    const float crestElevationWeight = smoothstep(0.08, 0.95, normalizedCrest);
    const float depthSupport = smoothstep(0.20, 2.20, resolvedDepthMeters);
    const float3 rawDistortedSunExit = -sunDirectionUnit + fluidNormalUnit * 0.48;
    const float distortedExitLengthSquared = dot(rawDistortedSunExit, rawDistortedSunExit);
    const float3 distortedSunExit =
        distortedExitLengthSquared > 1.0e-12 ? (rawDistortedSunExit * rsqrt(distortedExitLengthSquared)) : fluidNormalUnit;
    const float forwardScatterCosine = saturate(dot(viewDirectionUnit, distortedSunExit));
    const float forwardScatterLobe = forwardScatterCosine * forwardScatterCosine * forwardScatterCosine;
    const float grazingCrestComplement = 1.0 - saturate(dot(fluidNormalUnit, viewDirectionUnit));
    const float grazingCrestTransmission =
        (grazingCrestComplement > 1.0e-5 ? pow(grazingCrestComplement, 2.2) : 0.0) *
        saturate(dot(fluidNormalUnit, sunDirectionUnit) * 0.5 + 0.5);
    const float3 thinCrestSpectralTransmission =
        evaluateSpectralFluidTransmittanceRgb(absorptionCoefficientPerMeter, 1.45);
    const float scatterMask = crestElevationWeight * depthSupport * (1.0 - iceCoverFraction);
    const float3 solarCrestGlow =
        directSolarIrradianceOverPiRgb * (0.24 * forwardScatterLobe + 0.09 * grazingCrestTransmission);
    const float3 skyCrestGlow = diffuseSkyIrradianceRgb * (0.11 * grazingCrestTransmission);
    return (solarCrestGlow + skyCrestGlow) * thinCrestSpectralTransmission * scatterMask;
}

// Rebase-invariant cellular pancake/brash floe coverage mask for marginal sea-ice zones (Perovich 1996).
float evaluateMarginalSeaIceFloeCoverage(
    float iceCoverFraction, uint3 surfaceGrid, float2 surfaceChartMeters, float eyeDistanceMeters
) {
    if (iceCoverFraction <= 1.0e-3) {
        return 0.0;
    }
    if (iceCoverFraction >= 0.96) {
        return 1.0;
    }
    const float detailWeight = 1.0 - smoothstep(180.0, 900.0, eyeDistanceMeters);
    const float coarseCoverage = smoothstep(0.02, 0.92, iceCoverFraction);
    if (detailWeight <= 1.0e-3) {
        return coarseCoverage;
    }
    const float2 localVoxelCoordinates = surfaceChartMeters * max(float(surfaceGrid.z), 1.0);
    const float2 localVoxelFloor = floor(localVoxelCoordinates);
    const float2 localVoxelFraction = localVoxelCoordinates - localVoxelFloor;
    const uint2 globalVoxelCell = surfaceGrid.xy + asuint(int2(localVoxelFloor)) + uint2(0x20000000u, 0x20000000u);
    const float floeBroad = evaluateFluidAdvectedCellularFoamSample(
        globalVoxelCell, localVoxelFraction, 5u, 0.25, float2(0.0, 0.0), uint3(137u, 293u, 521u));
    const float floeBrash = evaluateFluidAdvectedCellularFoamSample(
        globalVoxelCell, localVoxelFraction, 3u, 0.25, float2(0.0, 0.0), uint3(677u, 113u, 881u));
    const float floeSignal = saturate(0.50 + 0.58 * floeBroad + 0.22 * floeBrash);
    const float floeThreshold = 1.0 - iceCoverFraction;
    const float crispFloeMask = smoothstep(floeThreshold - 0.14, floeThreshold + 0.14, floeSignal);
    return lerp(coarseCoverage, crispFloeMask, detailWeight);
}
