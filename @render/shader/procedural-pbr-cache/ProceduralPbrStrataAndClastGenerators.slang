// Physical microstructure generators Part 2 (<= 250 lines): crisp asymmetric stepped geological strata with
// incised horizontal parting planes, angular planar rock cleavage blocks + hairline fractures (zero curved 4x2
// pillows), tightly packed rounded cobbles vs angular scree clasts, polygonal desiccation cracks, and wind ripples.
// References: Perlin (2002); Worley (1996); Quilez (2013) (docs/credits.md).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrMineralGenerators.slang"

// 3. Asymmetric stepped sedimentary strata with discrete per-bed mineral tint & angular planar block fractures.
void accumulateGeologicalStrataAndFractures(
    float2 unitTextureCoordinates, float3 octaveBroad, float3 octaveMedium, float beddingFrequencyPerMeter,
    float fractureDensity, float weatheringAge, float clastPackingStrength, float polygonalShrinkageStrength,
    float organicLitterFraction, float tileWorldSpanMeters, uint seed,
    inout ProceduralPbrSynthesisAccumulator accumulatorInOut, out float beddingColorShiftOut
) {
    beddingColorShiftOut = 0.0;

    // 3a. Crisp stepped sedimentary bedding (exact integer vertical period wraps 100% seamlessly at v = 0/1).
    if (beddingFrequencyPerMeter > 0.04) {
        const uint bedPeriod = clamp(uint(round(beddingFrequencyPerMeter * tileWorldSpanMeters)), 2u, 16u);
        const float bedActivation =
            smoothstep(0.04, 0.22, beddingFrequencyPerMeter) * saturate(beddingFrequencyPerMeter * 0.62);
        const float verticalWarp = octaveBroad.x * 0.015 + octaveMedium.x * 0.005;
        const float2 verticalWarpGradient = octaveBroad.yz * (0.015 / 8.0) + octaveMedium.yz * (0.005 / 16.0);
        const float bedPosition = frac(unitTextureCoordinates.y + verticalWarp) * float(bedPeriod);
        const uint bedIndex = min(uint(floor(bedPosition)), bedPeriod - 1u);
        const uint nextBedIndex = (bedIndex + 1u) % bedPeriod;
        const float bedFraction = frac(bedPosition);

        const uint bedHash = proceduralPbrHashBits(uint3(bedIndex, 17u, seed + 701u));
        const uint nextBedHash = proceduralPbrHashBits(uint3(nextBedIndex, 17u, seed + 701u));
        const float alternatingPolarity = ((bedIndex & 1u) == 0u) ? 1.0 : -1.0;
        const float nextAlternatingPolarity = ((nextBedIndex & 1u) == 0u) ? 1.0 : -1.0;
        const float currentBedTone =
            alternatingPolarity * 0.55 + (float(bedHash & 0xFFu) * (2.0 / 255.0) - 1.0) * 0.45;
        const float nextBedTone =
            nextAlternatingPolarity * 0.55 + (float(nextBedHash & 0xFFu) * (2.0 / 255.0) - 1.0) * 0.45;
        const float currentBedResistance = float((bedHash >> 8u) & 0xFFu) * (1.0 / 255.0);
        const float nextBedResistance = float((nextBedHash >> 8u) & 0xFFu) * (1.0 / 255.0);
        const float currentBedChroma = float((bedHash >> 16u) & 0xFFu) * (2.0 / 255.0) - 1.0;
        const float nextBedChroma = float((nextBedHash >> 16u) & 0xFFu) * (2.0 / 255.0) - 1.0;

        // Smooth C1 transition strictly within the narrow parting seam (top 14% of each bed), flat resistant bed body.
        const float seamBlend = smoothstep(0.86, 1.0, bedFraction);
        const float bedTone = lerp(currentBedTone, nextBedTone, seamBlend);
        const float bedResistance = lerp(currentBedResistance, nextBedResistance, seamBlend);
        const float bedChroma = lerp(currentBedChroma, nextBedChroma, seamBlend);

        // Asymmetric stepped sedimentary ledge profile (resistant cap + recessed parting seam) survives mid-range mips
        // cleanly while staying strictly zero-mean in albedo so flat bedding planes match unbedded reference luminance.
        const float distanceFromParting = min(bedFraction, 1.0 - bedFraction);
        const float partingWidth = lerp(0.11, 0.17, weatheringAge);
        const float partingGroove = 1.0 - smoothstep(0.010, partingWidth, distanceFromParting);
        const float partingSlopeSign = bedFraction < 0.5 ? 1.0 : -1.0;
        const float partingSlopeBand =
            smoothstep(0.0, partingWidth * 0.9, distanceFromParting) *
            (1.0 - smoothstep(partingWidth * 0.6, partingWidth * 1.45, distanceFromParting));

        const float bedPhaseRadians = (unitTextureCoordinates.y + verticalWarp) * (6.28318530718 * float(bedPeriod));
        const float steppedProfile = sin(bedPhaseRadians) + 0.34 * sin(bedPhaseRadians * 2.0 + 0.8);
        const float steppedProfileSlope = (cos(bedPhaseRadians) + 0.68 * cos(bedPhaseRadians * 2.0 + 0.8)) * 0.32;
        const float laminationPhase = bedFraction * 18.84955592;
        const float microLamination = sin(laminationPhase + currentBedTone * 2.0) * 0.16;
        const float microLaminationSlope = cos(laminationPhase + currentBedTone * 2.0) * 0.14;

        const float bedHeightDelta =
            ((bedResistance - 0.5) * 0.14 + steppedProfile * 0.08 - (partingGroove - 0.15) * 0.20 + microLamination * 0.03) * bedActivation;
        const float verticalSlopeScalar =
            (partingSlopeSign * partingSlopeBand * 0.96 + steppedProfileSlope * 1.28 + microLaminationSlope * 0.18) *
            bedActivation * lerp(1.0, 0.82, weatheringAge);

        accumulatorInOut.heightScalar += bedHeightDelta;
        accumulatorInOut.heightTextureGradient += (float2(0.0, 1.0) + verticalWarpGradient) * verticalSlopeScalar;
        accumulatorInOut.cavityAmbientOcclusion *= 1.0 - partingGroove * (0.26 * bedActivation);
        accumulatorInOut.mineralChromaticBias += bedChroma * (0.48 * bedActivation);
        accumulatorInOut.roughnessOffset += partingGroove * (0.05 * bedActivation);
        beddingColorShiftOut = (bedTone * 1.04 + steppedProfile * 0.44 - (partingGroove - 0.08) * 0.54 + microLamination * 0.20) * bedActivation;
    }

    // 3b. Angular planar rock cleavage blocks (flat cleaved polygonal facets) + sharp hairline joint fractures (8x8):
    // zero curved 4x2 pillow hills -> flat dihedral rock faces crisp at both 0.5 m close-up and 18-100 m cliff range.
    if (fractureDensity > 0.04) {
        const float fractureActivation = smoothstep(0.04, 0.16, fractureDensity) * fractureDensity;
        const float blockCleavageEligibility = (1.0 - 0.85 * saturate(clastPackingStrength)) *
            (1.0 - 0.72 * saturate(polygonalShrinkageStrength)) * (1.0 - 0.90 * saturate(organicLitterFraction));
        const float2 crackCoordinates = unitTextureCoordinates + float2(octaveBroad.x, octaveMedium.x) * 0.014;
        const PeriodicCellularSample primaryJoint =
            evaluatePeriodicCellularTwoDimensional(crackCoordinates, uint2(8u, 8u), 0.90, seed + 733u);
        const float crackWidth = lerp(0.022, 0.048, weatheringAge) * lerp(0.85, 1.15, fractureDensity);
        const float creaseMask = 1.0 - smoothstep(0.006, crackWidth, primaryJoint.edgeBisectorDistance);
        const float creaseBevel = (1.0 - creaseMask) * smoothstep(0.0, crackWidth * 1.4, primaryJoint.edgeBisectorDistance) *
            (1.0 - smoothstep(crackWidth * 0.9, crackWidth * 2.1, primaryJoint.edgeBisectorDistance));

        const float crackDepth = fractureActivation * lerp(0.16, 0.10, weatheringAge);
        const float freshness = lerp(1.0, 0.52, weatheringAge);
        const float beddingSuppression = smoothstep(0.15, 0.85, beddingFrequencyPerMeter);
        const float columnarCleavageSelector = smoothstep(0.72, 0.84, fractureDensity) * (1.0 - beddingSuppression);
        const float2 facetAxisBalance = lerp(lerp(float2(1.0, 1.0), float2(1.52, 0.50), columnarCleavageSelector),
            float2(0.90, 0.18), beddingSuppression);
        float2 planarBlockSlope =
            (primaryJoint.cellFacetTilt * facetAxisBalance) * (0.20 * fractureActivation * freshness * blockCleavageEligibility);
        // Keep block albedo subtle (zero flat military-camo Voronoi polygons on close-up slabs); real rock blocks read
        // through planar cleaved normal faces + sharp dark hairline joints.
        float blockToneDelta = (primaryJoint.cellRandomTone - 0.5) * 0.14 * fractureActivation * blockCleavageEligibility;
        if (blockCleavageEligibility > 0.15 && fractureDensity > 0.35) {
            const float macroCleavageWeight = smoothstep(0.35, 0.72, fractureDensity) * blockCleavageEligibility * freshness;
            const uint2 coarsePeriod = (columnarCleavageSelector > 0.5 || beddingSuppression > 0.45) ? uint2(4u, 2u) : uint2(4u, 4u);
            const PeriodicCellularSample coarseCleavage =
                evaluatePeriodicCellularTwoDimensional(crackCoordinates, coarsePeriod, 0.86, seed + 613u);
            const float coarseEdgeMask = 1.0 - smoothstep(0.008, 0.044, coarseCleavage.edgeBisectorDistance);
            const float coarseEdgeBevel = (1.0 - coarseEdgeMask) * smoothstep(0.0, 0.065, coarseCleavage.edgeBisectorDistance) *
                (1.0 - smoothstep(0.044, 0.115, coarseCleavage.edgeBisectorDistance));
            const float2 inverseCoarsePeriod = 1.0 / float2(coarsePeriod);
            const float macroSlopeAmplitude = lerp(0.42, 0.84, max(columnarCleavageSelector, beddingSuppression * 0.62));
            planarBlockSlope += (coarseCleavage.cellFacetTilt * facetAxisBalance) * (macroSlopeAmplitude * macroCleavageWeight) +
                (coarseCleavage.edgeTextureGradient * inverseCoarsePeriod) * (coarseEdgeBevel * 0.44 * macroCleavageWeight);
            const float blockContrastScale = lerp(0.22, 1.12, beddingSuppression);
            blockToneDelta += (coarseCleavage.cellRandomTone - 0.5) * (blockContrastScale * macroCleavageWeight) -
                              (coarseEdgeMask - 0.05) * (lerp(0.42, 0.72, beddingSuppression) * macroCleavageWeight);
            accumulatorInOut.heightScalar += ((coarseCleavage.cellRandomTone - 0.5) * 0.08 - (coarseEdgeMask - 0.05) * 0.12) * macroCleavageWeight;
            accumulatorInOut.cavityAmbientOcclusion *= 1.0 - coarseEdgeMask * (0.36 * macroCleavageWeight);
        }

        accumulatorInOut.heightScalar -= (creaseMask - 0.08) * crackDepth;
        accumulatorInOut.heightTextureGradient +=
            (primaryJoint.edgeTextureGradient * (1.0 / 8.0)) * (creaseBevel * 0.34 * fractureActivation) + planarBlockSlope;
        accumulatorInOut.cavityAmbientOcclusion *= 1.0 - creaseMask * (0.26 * fractureActivation);
        accumulatorInOut.mineralToneSignal += blockToneDelta - creaseMask * (0.16 * fractureActivation);
        accumulatorInOut.roughnessOffset += creaseMask * (0.06 * fractureActivation);
    }
}

// 4. Packed rounded cobbles / sharp angular scree clasts, polygonal shrinkage desiccation cracks, and wind ripples.
void accumulatePackedClastsAndPolygonalCracks(
    float2 unitTextureCoordinates, float2 warpedCoordinates, float3 octaveBroad, float3 octaveMedium,
    float clastPackingStrength, float polygonalShrinkageStrength, float directionalDriftStrength, float fractureDensity,
    float weatheringAge, float grainSizeMeters, float tileWorldSpanMeters, uint seed,
    inout ProceduralPbrSynthesisAccumulator accumulatorInOut
) {
    // 4a. Multi-scale packed rounded cobbles (high weatheringAge) vs sharp angular scree fragments (high fracture).
    if (clastPackingStrength > 0.04) {
        const float packingActivation = smoothstep(0.04, 0.18, clastPackingStrength) * clastPackingStrength;
        const float roundness = saturate(weatheringAge * (1.15 - 0.65 * fractureDensity));
        const float rawClastCells = clamp(tileWorldSpanMeters / max(grainSizeMeters * 1.35, 0.075), 8.0, 32.0);
        const uint clastShift = clamp(uint(round(log2(rawClastCells))), 3u, 5u);
        const uint clastPeriod = 1u << clastShift;
        const float inverseClastPeriod = 1.0 / max(float(clastPeriod), 1.0);

        const PeriodicCellularSample primaryClast =
            evaluatePeriodicCellularTwoDimensional(warpedCoordinates, uint2(clastPeriod, clastPeriod), 0.88, seed + 1153u);
        const PeriodicCellularSample secondaryPebble =
            evaluatePeriodicCellularTwoDimensional(warpedCoordinates, uint2(32u, 32u), 0.88, seed + 1229u);

        const float mortarWidth = lerp(0.036, 0.088, roundness);
        const float shoulderEnd = lerp(0.15, 0.32, roundness);
        const float primaryClastBody = smoothstep(mortarWidth, shoulderEnd, primaryClast.edgeBisectorDistance);
        const float primaryCrown = 1.0 - smoothstep(0.06, 0.80, primaryClast.nearestDistance);
        const float roundedCobbleProfile = primaryClastBody * (0.62 + 0.38 * primaryCrown);
        const float angularScreeProfile = smoothstep(0.028, 0.15, primaryClast.edgeBisectorDistance);
        const float clastProfile = lerp(angularScreeProfile, roundedCobbleProfile, roundness);

        const float gapWeight = 1.0 - primaryClastBody;
        const float smallPebbleProfile =
            smoothstep(0.04, 0.24, secondaryPebble.edgeBisectorDistance) *
            (0.68 + 0.32 * (1.0 - smoothstep(0.08, 0.78, secondaryPebble.nearestDistance)));
        const float combinedClastHeight = max(clastProfile, smallPebbleProfile * 0.58);
        const float intersticeShadow = 1.0 - smoothstep(0.0, 0.32, combinedClastHeight);

        const float shoulderSlopeBand =
            smoothstep(mortarWidth * 0.55, shoulderEnd * 0.85, primaryClast.edgeBisectorDistance) *
            (1.0 - smoothstep(shoulderEnd * 0.75, shoulderEnd * 1.40, primaryClast.edgeBisectorDistance));
        const float2 roundedSlope =
            (primaryClast.edgeTextureGradient * inverseClastPeriod) * (shoulderSlopeBand * 0.62) -
            (primaryClast.nearestTextureGradient * inverseClastPeriod) * (primaryClastBody * 0.18);
        const float2 angularSlope =
            (primaryClast.edgeTextureGradient * inverseClastPeriod) * (shoulderSlopeBand * 0.52) +
            primaryClast.cellFacetTilt * (0.38 * primaryClastBody);

        const float clastLithologyTone =
            lerp((primaryClast.cellRandomTone - 0.5) * 1.55, (secondaryPebble.cellRandomTone - 0.5) * 0.90, gapWeight * 0.75);
        const float clastLithologyChroma =
            lerp((primaryClast.cellSecondaryRandom - 0.5) * 1.25, (secondaryPebble.cellSecondaryRandom - 0.5) * 0.65, gapWeight * 0.75);

        // Center clast height cleanly near 0.50 so Height-Blend stays unbiased across boundaries.
        accumulatorInOut.heightScalar =
            lerp(accumulatorInOut.heightScalar, saturate(0.08 + combinedClastHeight * 0.82), packingActivation * 0.92);
        accumulatorInOut.heightTextureGradient = lerp(
            accumulatorInOut.heightTextureGradient,
            lerp(angularSlope, roundedSlope, roundness) +
                (secondaryPebble.edgeTextureGradient * (1.0 / 32.0)) * (gapWeight * 0.18),
            packingActivation * 0.90);
        accumulatorInOut.cavityAmbientOcclusion *= 1.0 - intersticeShadow * (0.64 * packingActivation);
        accumulatorInOut.mineralToneSignal += (clastLithologyTone - (intersticeShadow - 0.20) * 0.86) * packingActivation;
        accumulatorInOut.mineralChromaticBias += clastLithologyChroma * (0.75 * packingActivation);
        accumulatorInOut.roughnessOffset += (intersticeShadow * 0.10 - primaryClastBody * roundness * 0.05) * packingActivation;
    }

    // 4b. Polygonal desiccation mud-cracks / evaporite contraction plates (sharp V-fissures, flat matte plates).
    if (polygonalShrinkageStrength > 0.04) {
        const float shrinkActivation = smoothstep(0.04, 0.18, polygonalShrinkageStrength) * polygonalShrinkageStrength;
        const float2 shrinkCoordinates = unitTextureCoordinates + float2(octaveBroad.x, octaveMedium.x) * 0.014;
        const PeriodicCellularSample primaryPlate =
            evaluatePeriodicCellularTwoDimensional(shrinkCoordinates, uint2(8u, 8u), 0.86, seed + 1319u);
        const PeriodicCellularSample secondaryPlate =
            evaluatePeriodicCellularTwoDimensional(shrinkCoordinates, uint2(16u, 16u), 0.88, seed + 1381u);

        const float majorCrackWidth = lerp(0.052, 0.092, weatheringAge);
        const float majorCrackMask = 1.0 - smoothstep(0.010, majorCrackWidth, primaryPlate.edgeBisectorDistance);
        const float minorCrackMask = (1.0 - smoothstep(0.008, 0.065, secondaryPlate.edgeBisectorDistance)) * 0.62;
        const float combinedCrack = saturate(max(majorCrackMask, minorCrackMask));

        const float lipCurlBand =
            smoothstep(majorCrackWidth * 0.7, majorCrackWidth * 1.6, primaryPlate.edgeBisectorDistance) *
            (1.0 - smoothstep(majorCrackWidth * 1.8, majorCrackWidth * 3.8, primaryPlate.edgeBisectorDistance));
        const float crackWallSlope =
            (1.0 - majorCrackMask) * smoothstep(0.0, majorCrackWidth * 1.4, primaryPlate.edgeBisectorDistance) *
            (1.0 - smoothstep(majorCrackWidth * 0.9, majorCrackWidth * 2.2, primaryPlate.edgeBisectorDistance));

        accumulatorInOut.heightScalar += (lipCurlBand * 0.09 - (combinedCrack - 0.15) * 0.34) * shrinkActivation;
        accumulatorInOut.heightTextureGradient +=
            ((primaryPlate.edgeTextureGradient * (1.0 / 8.0)) * (crackWallSlope * 0.64 - lipCurlBand * 0.14) +
             (secondaryPlate.edgeTextureGradient * (1.0 / 16.0)) * (minorCrackMask * 0.28)) *
            shrinkActivation;
        accumulatorInOut.cavityAmbientOcclusion *= 1.0 - combinedCrack * (0.64 * shrinkActivation);
        accumulatorInOut.mineralToneSignal +=
            ((primaryPlate.cellRandomTone - 0.5) * 0.32 - (combinedCrack - 0.14) * 0.88 + lipCurlBand * 0.18) * shrinkActivation;
        accumulatorInOut.roughnessOffset += (0.04 + combinedCrack * 0.06) * shrinkActivation;
    }

    // 4c. Delicate bifurcating asymmetric wind/flow ripples (zero rigid diagonal corduroy bars).
    if (directionalDriftStrength > 0.04) {
        const float driftActivation = smoothstep(0.04, 0.18, directionalDriftStrength) * directionalDriftStrength;
        const uint rippleCount = clamp(uint(round(lerp(8.0, 14.0, 1.0 - saturate(grainSizeMeters * 12.0)))), 6u, 16u);
        const float3 asymmetricRipples = evaluatePeriodicAsymmetricWindRipples(
            unitTextureCoordinates, octaveBroad, octaveMedium, rippleCount, seed + 1019u);
        accumulatorInOut.heightScalar += asymmetricRipples.x * (0.14 * driftActivation);
        accumulatorInOut.heightTextureGradient +=
            (asymmetricRipples.yz / max(float(rippleCount), 1.0)) * (0.34 * driftActivation);
        accumulatorInOut.cavityAmbientOcclusion *=
            1.0 - (1.0 - smoothstep(-0.55, 0.25, asymmetricRipples.x)) * (0.12 * driftActivation);
        accumulatorInOut.mineralToneSignal += asymmetricRipples.x * (0.14 * driftActivation);
    }
}
