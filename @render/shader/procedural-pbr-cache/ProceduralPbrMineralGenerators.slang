// Physical microstructure generators Part 1 (<= 250 lines): interlocking crystalline mineral mosaics (flat-tilted
// crystal cleavage facets, multi-mineral segregation, foliation), discrete concave vesicular micro-pores, and
// matte fibrous organic crumbs. All slopes are dimensionless tangent gradients (zero rubbery pillow domes).
// References: Perlin (2002); Worley (1996); Quilez (2013) (docs/credits.md).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrPeriodicPrimitives.slang"

struct ProceduralPbrSynthesisAccumulator {
    float heightScalar;
    float2 heightTextureGradient;
    float cavityAmbientOcclusion;
    float mineralToneSignal;
    float mineralChromaticBias;
    float organicTuftZeroMean;
    float roughnessOffset;
};

// 1. Interlocking multi-scale crystalline mineral mosaic: planar tilted cleavage faces, subtle inter-crystal grain
// boundaries, and zero-mean three-mineral tonal & chromatic speckle.
void accumulateCrystallineMineralMosaic(
    float2 warpedCoordinates, float crystallineMosaicStrength, float grainSizeMeters, float beddingFrequencyPerMeter,
    float weatheringAge, float tileWorldSpanMeters, uint seed, inout ProceduralPbrSynthesisAccumulator accumulatorInOut
) {
    if (crystallineMosaicStrength <= 0.04) {
        return;
    }
    const float activation = smoothstep(0.04, 0.20, crystallineMosaicStrength) * crystallineMosaicStrength;
    const float targetCells = clamp(tileWorldSpanMeters / max(grainSizeMeters * 3.0, 0.032), 16.0, 64.0);
    const uint baseShift = clamp(uint(round(log2(targetCells))), 4u, 6u);
    const uint horizontalPeriod = 1u << baseShift;
    const bool foliatedStretch = (beddingFrequencyPerMeter > 0.65);
    const uint2 crystalPeriod = foliatedStretch
        ? uint2(max(horizontalPeriod >> 1u, 16u), min(horizontalPeriod, 64u))
        : uint2(horizontalPeriod, horizontalPeriod);

    const PeriodicCellularSample primaryCrystal =
        evaluatePeriodicCellularTwoDimensional(warpedCoordinates, crystalPeriod, 0.90, seed + 577u);
    const float2 inverseCrystalPeriod = float2(1.0 / max(float(crystalPeriod.x), 1.0), 1.0 / max(float(crystalPeriod.y), 1.0));

    // Crisp 3-mineral salt-and-pepper segregation centered at zero mean: dark biotite flecks, feldspar, bright quartz.
    const float mineralSpecies = primaryCrystal.cellRandomTone;
    const float darkMineralFleck = 1.0 - smoothstep(0.14, 0.30, mineralSpecies);
    const float brightMineralFleck = smoothstep(0.68, 0.86, mineralSpecies);
    const float crystalAlbedoDelta = (brightMineralFleck * 0.92 - darkMineralFleck * 0.90) + (mineralSpecies - 0.5) * 0.38;
    const float crystalChromaDelta = (primaryCrystal.cellSecondaryRandom - 0.5) * 0.38;

    // Sharp inter-crystal boundary hairline groove + flat-tilted planar cleavage face (dimensionless tangent slope).
    const float boundaryGroove = 1.0 - smoothstep(0.010, 0.085, primaryCrystal.edgeBisectorDistance);
    const float boundarySlope =
        (1.0 - boundaryGroove) * smoothstep(0.0, 0.085, primaryCrystal.edgeBisectorDistance) * 0.85;
    const float crystalReliefHeight = (mineralSpecies - 0.5) * 0.14 - (boundaryGroove - 0.12) * 0.10;
    const float freshnessScale = lerp(1.0, 0.58, weatheringAge);

    const float2 unitEdgeGradient = primaryCrystal.edgeTextureGradient * inverseCrystalPeriod;
    accumulatorInOut.heightScalar += crystalReliefHeight * activation;
    accumulatorInOut.heightTextureGradient +=
        primaryCrystal.cellFacetTilt * (0.26 * activation * freshnessScale) +
        unitEdgeGradient * (boundarySlope * 0.24 * activation * freshnessScale);
    accumulatorInOut.cavityAmbientOcclusion *= 1.0 - boundaryGroove * (0.18 * activation);
    accumulatorInOut.mineralToneSignal += crystalAlbedoDelta * (0.96 * activation);
    accumulatorInOut.mineralChromaticBias += crystalChromaDelta * activation;
    accumulatorInOut.roughnessOffset +=
        (boundaryGroove * 0.08 - (brightMineralFleck - 0.22) * 0.06) * activation * freshnessScale;

    // Secondary fine interlocking micro-crystals (64x64) for crisp close-up crystalline speckle at 0.5 m eye distance.
    if (crystallineMosaicStrength > 0.42 && crystalPeriod.x < 64u) {
        const float fineActivation = smoothstep(0.42, 0.85, crystallineMosaicStrength);
        const PeriodicCellularSample fineCrystal =
            evaluatePeriodicCellularTwoDimensional(warpedCoordinates, uint2(64u, 64u), 0.88, seed + 641u);
        const float fineTone = (fineCrystal.cellRandomTone - 0.5) * 0.96;
        const float fineBoundary = 1.0 - smoothstep(0.015, 0.11, fineCrystal.edgeBisectorDistance);
        accumulatorInOut.heightScalar += ((fineCrystal.cellRandomTone - 0.5) * 0.05 - (fineBoundary - 0.12) * 0.03) * fineActivation;
        accumulatorInOut.heightTextureGradient +=
            fineCrystal.cellFacetTilt * (0.16 * fineActivation * freshnessScale);
        accumulatorInOut.cavityAmbientOcclusion *= 1.0 - fineBoundary * (0.09 * fineActivation);
        accumulatorInOut.mineralToneSignal += fineTone * (0.64 * fineActivation);
        accumulatorInOut.roughnessOffset += (fineBoundary * 0.05 - fineTone * 0.04) * fineActivation;
    }
}

// 2. Discrete concave vesicular gas-bubble pores / dissolution vugs and matte fibrous organic crumbs.
void accumulateVesicularPoresAndOrganicCrumbs(
    float2 unitTextureCoordinates, float2 warpedCoordinates, float3 octaveFine, float3 octaveGrain,
    float vesicularPoreStrength, float porosity, float organicLitterFraction, float directionalDriftStrength, uint seed,
    inout ProceduralPbrSynthesisAccumulator accumulatorInOut
) {
    // 2a. Discrete concave circular micro-vesicles / karst dissolution vugs (sharp rim, dark concave pit interior).
    if (vesicularPoreStrength > 0.04) {
        const float poreActivation = smoothstep(0.04, 0.18, vesicularPoreStrength) * vesicularPoreStrength;
        const PeriodicCellularSample coarsePore =
            evaluatePeriodicCellularTwoDimensional(warpedCoordinates, uint2(32u, 32u), 0.84, seed + 883u);
        const float pitCoverage = lerp(0.32, 0.72, vesicularPoreStrength);
        if (coarsePore.cellRandomTone < pitCoverage) {
            const float pitRadius = lerp(0.20, 0.38, coarsePore.cellSecondaryRandom);
            const float normalizedRadius = coarsePore.nearestDistance / max(pitRadius, 0.08);
            if (normalizedRadius < 1.15) {
                const float pitMask = 1.0 - smoothstep(0.18, 1.0, normalizedRadius);
                const float rimSlopeFactor =
                    smoothstep(0.16, 0.80, normalizedRadius) * (1.0 - smoothstep(0.80, 1.15, normalizedRadius));
                accumulatorInOut.heightScalar -= pitMask * (0.24 * poreActivation);
                accumulatorInOut.heightTextureGradient +=
                    (coarsePore.nearestTextureGradient * (1.0 / 32.0)) * (rimSlopeFactor * 0.64 * poreActivation);
                accumulatorInOut.cavityAmbientOcclusion *= 1.0 - pitMask * (0.62 * poreActivation);
                accumulatorInOut.mineralToneSignal -= pitMask * (0.64 * poreActivation);
                accumulatorInOut.roughnessOffset += pitMask * (0.09 * poreActivation);
            }
        }

        if (vesicularPoreStrength > 0.35) {
            const float microActivation = smoothstep(0.35, 0.78, vesicularPoreStrength);
            const PeriodicCellularSample microPore =
                evaluatePeriodicCellularTwoDimensional(unitTextureCoordinates, uint2(64u, 64u), 0.86, seed + 937u);
            if (microPore.cellRandomTone < 0.56) {
                const float microRadius = lerp(0.18, 0.36, microPore.cellSecondaryRandom);
                const float microNormalized = microPore.nearestDistance / max(microRadius, 0.08);
                if (microNormalized < 1.10) {
                    const float microMask = 1.0 - smoothstep(0.18, 1.0, microNormalized);
                    const float microRim =
                        smoothstep(0.18, 0.78, microNormalized) * (1.0 - smoothstep(0.78, 1.10, microNormalized));
                    accumulatorInOut.heightScalar -= microMask * (0.14 * microActivation);
                    accumulatorInOut.heightTextureGradient +=
                        (microPore.nearestTextureGradient * (1.0 / 64.0)) * (microRim * 0.42 * microActivation);
                    accumulatorInOut.cavityAmbientOcclusion *= 1.0 - microMask * (0.42 * microActivation);
                    accumulatorInOut.mineralToneSignal -= microMask * (0.38 * microActivation);
                }
            }
        }
    }

    // Subtle open matrix micro-porosity dimpling on porous matte rock/soil (wind-drifted grains fill open pores).
    const float openPoreFactor = porosity * (1.0 - 0.85 * directionalDriftStrength) * (1.0 - 0.65 * vesicularPoreStrength);
    if (openPoreFactor > 0.06) {
        const float poreDimple = saturate(-0.55 * octaveFine.x - 0.45 * octaveGrain.x);
        accumulatorInOut.heightScalar -= (poreDimple - 0.16) * (0.042 * openPoreFactor);
        accumulatorInOut.heightTextureGradient +=
            (octaveFine.yz * (0.055 / 32.0) + octaveGrain.yz * (0.040 / 64.0)) * openPoreFactor;
        accumulatorInOut.cavityAmbientOcclusion *= 1.0 - poreDimple * (0.08 * openPoreFactor);
    }

    // 2b. Matte fibrous organic litter, humus crumbs, and two-scale cellular bryophyte/turf cushion tufts (strictly
    // zero-mean luminance & chroma so close-up turf reads with crisp natural grain and depth instead of flat paint).
    if (organicLitterFraction > 0.04) {
        const PeriodicCellularSample cushionCell =
            evaluatePeriodicCellularTwoDimensional(warpedCoordinates, uint2(16u, 16u), 0.88, seed + 1453u);
        const PeriodicCellularSample bladeCluster =
            evaluatePeriodicCellularTwoDimensional(warpedCoordinates, uint2(64u, 64u), 0.90, seed + 1523u);
        const float cushionCrown = 1.0 - smoothstep(0.06, 0.82, cushionCell.nearestDistance);
        const float cushionEdgeCrevice = 1.0 - smoothstep(0.02, 0.18, cushionCell.edgeBisectorDistance);
        const float bladeCrown = 1.0 - smoothstep(0.08, 0.80, bladeCluster.nearestDistance);
        const float tuftDeviation =
            (cushionCrown - 0.50) * 0.44 + (bladeCrown - 0.50) * 0.34 + 0.22 * octaveFine.x + 0.18 * octaveGrain.x;
        const float tuftHeight = saturate(0.50 + tuftDeviation);
        const float creviceBias = saturate(1.10 - accumulatorInOut.heightScalar);
        const float organicMask =
            saturate(organicLitterFraction * (0.72 + 0.28 * creviceBias) * (0.78 + 0.38 * tuftHeight));
        const float2 cushionSlope =
            (cushionCell.edgeTextureGradient * (1.0 / 16.0)) * (cushionEdgeCrevice * 0.30) +
            cushionCell.cellFacetTilt * (0.14 * cushionCrown);
        const float2 bladeSlope =
            (bladeCluster.nearestTextureGradient * (1.0 / 64.0)) * (-0.22) + bladeCluster.cellFacetTilt * 0.16;
        const float2 fibrousSlope =
            cushionSlope + bladeSlope + octaveFine.yz * (0.20 / 32.0) + octaveGrain.yz * (0.18 / 64.0);
        accumulatorInOut.heightScalar =
            lerp(accumulatorInOut.heightScalar, saturate(0.50 + tuftDeviation * 0.72 - cushionEdgeCrevice * 0.14),
                 organicMask * 0.82);
        accumulatorInOut.heightTextureGradient =
            lerp(accumulatorInOut.heightTextureGradient, fibrousSlope, organicMask * 0.84);
        accumulatorInOut.cavityAmbientOcclusion *=
            1.0 - saturate((1.0 - tuftHeight) * 0.34 + cushionEdgeCrevice * 0.28) * organicMask;
        const float organicToneVariation =
            (cushionCell.cellRandomTone - 0.50) * 0.78 + (bladeCluster.cellRandomTone - 0.50) * 0.54 +
            octaveFine.x * 0.34 + octaveGrain.x * 0.26 - cushionEdgeCrevice * 0.36;
        accumulatorInOut.mineralToneSignal =
            lerp(accumulatorInOut.mineralToneSignal, organicToneVariation, organicMask * 0.86);
        accumulatorInOut.mineralChromaticBias = lerp(
            accumulatorInOut.mineralChromaticBias, (cushionCell.cellSecondaryRandom - 0.50) * 0.48, organicMask * 0.82);
        accumulatorInOut.organicTuftZeroMean = tuftDeviation * organicMask;
        accumulatorInOut.roughnessOffset += (0.06 + cushionEdgeCrevice * 0.04) * organicMask;
    }
}
