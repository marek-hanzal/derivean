// Band B (3,072..65,536 m) 4-8 step linear + binary-refinement stratigraphic shell raymarching with exact analytical
// bedding/cleavage-gradient normals, overhanging-ledge local self-shadowing, and smooth zero-pop handoff at the
// 3,072 m Band A and 65,536 m Band C boundaries (Policarpo, Oliveira, and Comba 2005, ACM SIGGRAPH I3D 2005,
// pp. 155-162; docs/credits.md).
#pragma once

#include "stratigraphic-shell/StratigraphicShellRecession.slang"

float3 evaluateCleavageAndPartingShadingNormal(CompiledStratigraphicShellBlock shellBlock, float3 hitPositionMeters,
                                               float3 wallNormalUnit, uint hitHorizonIndex, float fadeWeight) {
    const float3 localPositionMeters = computeShellLocalPositionMeters(shellBlock, hitPositionMeters);
    const float cleavageAmplitudeMeters = max(0.0, shellBlock.cleavageFrame.cleavageModulationParameters.x);
    float3 surfaceGradient =
        (evaluateSingleJointSetGradient(localPositionMeters,
                                        shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters,
                                        shellBlock.primaryJointAnchorPhaseOffset, cleavageAmplitudeMeters,
                                        saturate(shellBlock.cleavageFrame.cleavageModulationParameters.z)) +
         evaluateSingleJointSetGradient(localPositionMeters,
                                        shellBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters,
                                        shellBlock.secondaryJointAnchorPhaseOffset, cleavageAmplitudeMeters,
                                        saturate(shellBlock.cleavageFrame.cleavageModulationParameters.w))) *
        fadeWeight;
    if ((shellBlock.blockFlags & stratigraphicShellBlockFlagShadingOnlyCleavageNormals) != 0u && fadeWeight > 1.0e-5) {
        const StratigraphicHorizonRecord hitHorizon = shellBlock.horizons[hitHorizonIndex];
        const float partingSharpness = saturate(hitHorizon.wetnessDamageAndSharpness.w);
        if (partingSharpness > 1.0e-5) {
            const float stratigraphicElevationMeters =
                evaluateStratigraphicElevationMeters(shellBlock, hitPositionMeters);
            const float bottomGapMeters =
                abs(stratigraphicElevationMeters - hitHorizon.elevationRecessionAndCementation.x);
            const float topGapMeters = abs(hitHorizon.elevationRecessionAndCementation.y - stratigraphicElevationMeters);
            const float partingWidthMeters =
                max(0.05, 0.25 * shellBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters.w);
            const float notchFactor = 1.0 - smoothstep(0.0, partingWidthMeters, min(bottomGapMeters, topGapMeters));
            if (notchFactor > 1.0e-5) {
                const float3 beddingUpUnit = computeBeddingUpUnitNormal(shellBlock);
                const float partingSign = bottomGapMeters <= topGapMeters ? -1.0 : 1.0;
                surfaceGradient += beddingUpUnit * (partingSign * 0.35 * partingSharpness * notchFactor * fadeWeight);
            }
        }
    }
    const float3 tangentGradient = surfaceGradient - wallNormalUnit * dot(surfaceGradient, wallNormalUnit);
    return normalize(wallNormalUnit + tangentGradient);
}

float evaluateOverhangSelfShadowVisibility(CompiledStratigraphicShellBlock shellBlock, float3 hitPositionMeters,
                                           float hitRayDepthMeters, float3 macroWallUnitNormal,
                                           float3 hitSurfaceUnitNormal, float3 lightDirectionUnit,
                                           float shellFadeWeight, uint shadowStepCount) {
    if (dot(hitSurfaceUnitNormal, lightDirectionUnit) <= 0.0) {
        return 0.0;
    }
    const float lightOutwardCosine = dot(lightDirectionUnit, macroWallUnitNormal);
    if (lightOutwardCosine <= 1.0e-4 || hitRayDepthMeters <= 1.0e-3) {
        return 1.0;
    }

    const uint clampedShadowSteps = clamp(shadowStepCount, 4u, 8u);
    const float exitTravelMeters = hitRayDepthMeters / lightOutwardCosine;
    const float effectiveShellDepthMeters = max(shellBlock.shellDepthAndTransitionMeters.x * shellFadeWeight, 1.0e-3);
    float maximumOcclusion = 0.0;
    for (uint shadowStepIndex = 1u; shadowStepIndex <= clampedShadowSteps; ++shadowStepIndex) {
        const float stepFraction = float(shadowStepIndex) / float(clampedShadowSteps);
        const float3 shadowSampleMeters = hitPositionMeters + lightDirectionUnit * (exitTravelMeters * stepFraction);
        const float shadowRayDepthMeters = hitRayDepthMeters * (1.0 - stepFraction);
        uint blockerHorizonIndex = 0u;
        const float blockerRecessionMeters =
            evaluateStratigraphicShellRecessionMeters(shellBlock, shadowSampleMeters, blockerHorizonIndex) *
            shellFadeWeight;
        const float penetrationMeters = shadowRayDepthMeters - blockerRecessionMeters;
        if (penetrationMeters > 0.0) {
            maximumOcclusion = max(maximumOcclusion, saturate(penetrationMeters / (0.25 * effectiveShellDepthMeters)));
        }
    }
    return lerp(1.0, 1.0 - maximumOcclusion, shellFadeWeight);
}

StratigraphicShellRaymarchResult evaluateStratigraphicShellRaymarch(
    CompiledStratigraphicShellBlock shellBlock, float3 entryPositionMeters, float3 macroWallUnitNormal,
    float3 viewRayDirectionUnit, float3 lightDirectionUnit, float distanceFromObserverMeters, uint linearStepCount,
    uint binaryRefinementStepCount, uint shadowStepCount) {
    const float3 wallNormalUnit = normalize(macroWallUnitNormal);
    const float3 viewUnit = normalize(viewRayDirectionUnit);
    const float3 lightUnit = normalize(lightDirectionUnit);
    const float fadeWeight = evaluateStratigraphicShellDistanceFade(shellBlock, distanceFromObserverMeters);

    StratigraphicShellRaymarchResult result;
    result.hitPositionAndDisplacedDepthMeters = float4(entryPositionMeters, 0.0);
    result.surfaceNormalAndShadowVisibility = float4(wallNormalUnit, 1.0);
    result.effectiveAlbedoAndRoughness = float4(0.4, 0.4, 0.4, 0.85);
    result.cementationFraction = 0.5;
    result.shellFadeWeight = fadeWeight;
    result.hitHorizonIndex = 0u;
    result.hitValid = 0u;

    const uint clampedHorizonCount = min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    if (clampedHorizonCount == 0u) {
        return result;
    }

    uint entryHorizonIndex = 0u;
    const float entryRecessionMeters =
        evaluateStratigraphicShellRecessionMeters(shellBlock, entryPositionMeters, entryHorizonIndex) * fadeWeight;
    result.hitHorizonIndex = entryHorizonIndex;

    const float trueInwardCosine = -dot(viewUnit, wallNormalUnit);
    const float effectiveShellDepthMeters = max(shellBlock.shellDepthAndTransitionMeters.x, 0.0) * fadeWeight;
    float hitRayDepthMeters = 0.0;
    float3 hitPositionMeters = entryPositionMeters;
    float3 surfaceNormalUnit = wallNormalUnit;

    if (trueInwardCosine <= 1.0e-4) {
        result.hitValid = 0u;
    } else if (effectiveShellDepthMeters <= 1.0e-4 || entryRecessionMeters <= 1.0e-4) {
        result.hitValid = 1u;
        surfaceNormalUnit = evaluateCleavageAndPartingShadingNormal(shellBlock, hitPositionMeters, wallNormalUnit,
                                                                    entryHorizonIndex, fadeWeight);
    } else {
        const uint clampedLinearSteps = clamp(linearStepCount, 4u, 8u);
        const uint clampedBinarySteps = clamp(binaryRefinementStepCount, 4u, 8u);
        const float maximumRayTravelMeters = effectiveShellDepthMeters / max(trueInwardCosine, 0.15);

        float lowerTravelMeters = 0.0;
        float upperTravelMeters = maximumRayTravelMeters;
        uint lowerHorizonIndex = entryHorizonIndex;
        uint upperHorizonIndex = entryHorizonIndex;
        bool foundBracket = false;

        for (uint stepIndex = 1u; stepIndex <= clampedLinearSteps; ++stepIndex) {
            const float candidateTravelMeters =
                maximumRayTravelMeters * (float(stepIndex) / float(clampedLinearSteps));
            uint sampleHorizonIndex = 0u;
            const float sampleRecessionMeters =
                evaluateStratigraphicShellRecessionMeters(shellBlock, entryPositionMeters + viewUnit * candidateTravelMeters,
                                                          sampleHorizonIndex) *
                fadeWeight;
            if (candidateTravelMeters * trueInwardCosine >= sampleRecessionMeters) {
                upperTravelMeters = candidateTravelMeters;
                upperHorizonIndex = sampleHorizonIndex;
                foundBracket = true;
                break;
            }
            lowerTravelMeters = candidateTravelMeters;
            lowerHorizonIndex = sampleHorizonIndex;
        }

        if (foundBracket) {
            for (uint refinementIndex = 0u; refinementIndex < clampedBinarySteps; ++refinementIndex) {
                const float midpointTravelMeters = 0.5 * (lowerTravelMeters + upperTravelMeters);
                uint midpointHorizonIndex = 0u;
                const float midpointRecessionMeters =
                    evaluateStratigraphicShellRecessionMeters(
                        shellBlock, entryPositionMeters + viewUnit * midpointTravelMeters, midpointHorizonIndex) *
                    fadeWeight;
                if (midpointTravelMeters * trueInwardCosine >= midpointRecessionMeters) {
                    upperTravelMeters = midpointTravelMeters;
                    upperHorizonIndex = midpointHorizonIndex;
                } else {
                    lowerTravelMeters = midpointTravelMeters;
                    lowerHorizonIndex = midpointHorizonIndex;
                }
            }

            hitPositionMeters = entryPositionMeters + viewUnit * upperTravelMeters;
            hitRayDepthMeters = upperTravelMeters * trueInwardCosine;
            result.hitPositionAndDisplacedDepthMeters = float4(hitPositionMeters, upperTravelMeters);
            result.hitHorizonIndex = upperHorizonIndex;
            result.hitValid = 1u;

            if (lowerHorizonIndex != upperHorizonIndex) {
                const float3 beddingUpUnit = computeBeddingUpUnitNormal(shellBlock);
                const float3 analyticalNormalUnit = dot(viewUnit, beddingUpUnit) < 0.0 ? beddingUpUnit : -beddingUpUnit;
                surfaceNormalUnit = normalize(lerp(wallNormalUnit, analyticalNormalUnit, fadeWeight));
            } else {
                surfaceNormalUnit = evaluateCleavageAndPartingShadingNormal(shellBlock, hitPositionMeters,
                                                                            wallNormalUnit, upperHorizonIndex,
                                                                            fadeWeight);
            }
        }
    }

    const StratigraphicHorizonRecord hitHorizon = shellBlock.horizons[result.hitHorizonIndex];
    const float poreSaturation = saturate(hitHorizon.wetnessDamageAndSharpness.y);
    const float moistureDarkeningScale = 1.0 - saturate(hitHorizon.wetnessDamageAndSharpness.x) * poreSaturation;
    const float shadowVisibility = evaluateOverhangSelfShadowVisibility(
        shellBlock, hitPositionMeters, hitRayDepthMeters, wallNormalUnit, surfaceNormalUnit, lightUnit, fadeWeight,
        shadowStepCount);

    result.surfaceNormalAndShadowVisibility = float4(surfaceNormalUnit, shadowVisibility);
    result.effectiveAlbedoAndRoughness =
        float4(hitHorizon.dryReflectanceAndRoughness.xyz * moistureDarkeningScale,
               clamp(hitHorizon.dryReflectanceAndRoughness.w * (1.0 - 0.35 * poreSaturation), 0.05, 0.99));
    result.cementationFraction = saturate(hitHorizon.elevationRecessionAndCementation.w);
    return result;
}
