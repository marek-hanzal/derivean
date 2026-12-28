// Band B (3..60 km) 4-8 step linear + binary-refinement stratigraphic shell raymarching with exact analytical
// bedding/cleavage normals, overhanging-ledge local self-shadowing, and smooth zero-pop handoff at the 3 km Band A
// boundary (Policarpo, Oliveira, and Comba 2005, ACM SIGGRAPH I3D 2005, pp. 155-162; docs/credits.md).
#pragma once

#include "stratigraphic-shell/StratigraphicShellBlock.slang"

float evaluateStratigraphicElevationMeters(CompiledStratigraphicShellBlock shellBlock, float3 chartPositionMeters) {
    const float offsetEastMeters = chartPositionMeters.x - shellBlock.referenceOriginAndDipGradients.x;
    const float offsetSouthMeters = chartPositionMeters.z - shellBlock.referenceOriginAndDipGradients.y;
    return chartPositionMeters.y + shellBlock.referenceOriginAndDipGradients.z * offsetEastMeters +
           shellBlock.referenceOriginAndDipGradients.w * offsetSouthMeters;
}

float3 computeBeddingUpUnitNormal(CompiledStratigraphicShellBlock shellBlock) {
    return normalize(float3(shellBlock.referenceOriginAndDipGradients.z, 1.0,
                            shellBlock.referenceOriginAndDipGradients.w));
}

uint locateStratigraphicHorizonIndex(CompiledStratigraphicShellBlock shellBlock, float stratigraphicElevationMeters) {
    const uint clampedCount = min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    if (clampedCount <= 1u) {
        return 0u;
    }
    if (stratigraphicElevationMeters < shellBlock.horizons[0u].elevationRecessionAndCementation.x) {
        return 0u;
    }
    for (uint horizonIndex = 0u; horizonIndex < clampedCount; ++horizonIndex) {
        const float topElevationMeters = shellBlock.horizons[horizonIndex].elevationRecessionAndCementation.y;
        if (stratigraphicElevationMeters <= topElevationMeters) {
            return horizonIndex;
        }
    }
    return clampedCount - 1u;
}

float evaluateStratigraphicShellRecessionMeters(
    CompiledStratigraphicShellBlock shellBlock, float3 chartPositionMeters, out uint resolvedHorizonIndex
) {
    const float stratigraphicElevationMeters = evaluateStratigraphicElevationMeters(shellBlock, chartPositionMeters);
    resolvedHorizonIndex = locateStratigraphicHorizonIndex(shellBlock, stratigraphicElevationMeters);
    const StratigraphicHorizonRecord activeHorizon = shellBlock.horizons[resolvedHorizonIndex];
    float recessionMeters = max(0.0, activeHorizon.elevationRecessionAndCementation.z);

    const float cleavageAmplitudeMeters = max(0.0, shellBlock.cleavageFrame.cleavageModulationParameters.x);
    const float primaryStrength = saturate(shellBlock.cleavageFrame.cleavageModulationParameters.z);
    if (cleavageAmplitudeMeters > 1.0e-5 && primaryStrength > 1.0e-5) {
        const float3 primaryNormal = shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters.xyz;
        const float primarySpacing = max(shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters.w, 1.0e-3);
        const float phaseFraction = frac(dot(chartPositionMeters, primaryNormal) / primarySpacing);
        recessionMeters += cleavageAmplitudeMeters * primaryStrength * abs(2.0 * phaseFraction - 1.0);
    }

    const float notchDepthMeters = max(0.0, shellBlock.cleavageFrame.cleavageModulationParameters.y);
    const float partingSharpness = saturate(activeHorizon.wetnessDamageAndSharpness.w);
    if (notchDepthMeters > 1.0e-5 && partingSharpness > 1.0e-5) {
        const float bottomGapMeters = abs(stratigraphicElevationMeters - activeHorizon.elevationRecessionAndCementation.x);
        const float topGapMeters = abs(activeHorizon.elevationRecessionAndCementation.y - stratigraphicElevationMeters);
        const float nearestPartingGapMeters = min(bottomGapMeters, topGapMeters);
        const float partingWidthMeters = max(0.05, 0.25 * shellBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters.w);
        const float notchFactor = 1.0 - smoothstep(0.0, partingWidthMeters, nearestPartingGapMeters);
        recessionMeters += notchDepthMeters * partingSharpness * notchFactor;
    }

    return clamp(recessionMeters, 0.0, max(shellBlock.shellDepthAndTransitionMeters.x, 0.0));
}

float evaluateStratigraphicShellDistanceFade(CompiledStratigraphicShellBlock shellBlock, float distanceFromObserverMeters) {
    const float nearFade = smoothstep(shellBlock.shellDepthAndTransitionMeters.y,
                                      shellBlock.shellDepthAndTransitionMeters.z, distanceFromObserverMeters);
    const float farFade = 1.0 - smoothstep(shellBlock.shellDepthAndTransitionMeters.w,
                                           shellBlock.farTransitionAndElevationBoundsMeters.x,
                                           distanceFromObserverMeters);
    return saturate(nearFade * farFade);
}

float evaluateOverhangSelfShadowVisibility(
    CompiledStratigraphicShellBlock shellBlock, float3 hitPositionMeters, float hitRayDepthMeters,
    float3 macroWallUnitNormal, float3 hitSurfaceUnitNormal, float3 lightDirectionUnit, float shellFadeWeight,
    uint shadowStepCount
) {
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
            const float stepOcclusion = saturate(penetrationMeters / (0.25 * effectiveShellDepthMeters));
            maximumOcclusion = max(maximumOcclusion, stepOcclusion);
        }
    }
    return lerp(1.0, 1.0 - maximumOcclusion, shellFadeWeight);
}

StratigraphicShellRaymarchResult evaluateStratigraphicShellRaymarch(
    CompiledStratigraphicShellBlock shellBlock, float3 entryPositionMeters, float3 macroWallUnitNormal,
    float3 viewRayDirectionUnit, float3 lightDirectionUnit, float distanceFromObserverMeters, uint linearStepCount,
    uint binaryRefinementStepCount, uint shadowStepCount
) {
    StratigraphicShellRaymarchResult result;
    result.hitPositionMeters = entryPositionMeters;
    result.displacedRayDepthMeters = 0.0;
    result.surfaceUnitNormal = normalize(macroWallUnitNormal);
    result.overhangSelfShadowVisibility = 1.0;
    result.effectiveAlbedoRedGreenBlue = float3(0.4, 0.4, 0.4);
    result.effectiveRoughness = 0.85;
    result.cementationFraction = 0.5;
    result.shellFadeWeight = evaluateStratigraphicShellDistanceFade(shellBlock, distanceFromObserverMeters);
    result.hitHorizonIndex = 0u;
    result.hitValid = false;

    const uint clampedHorizonCount = min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    if (clampedHorizonCount == 0u) {
        return result;
    }

    const float3 wallNormalUnit = normalize(macroWallUnitNormal);
    const float3 viewUnit = normalize(viewRayDirectionUnit);
    const float3 lightUnit = normalize(lightDirectionUnit);
    const float maximumShellDepthMeters = max(shellBlock.shellDepthAndTransitionMeters.x, 0.0);

    uint entryHorizonIndex = 0u;
    const float entryRecessionMeters =
        evaluateStratigraphicShellRecessionMeters(shellBlock, entryPositionMeters, entryHorizonIndex) *
        result.shellFadeWeight;
    result.hitHorizonIndex = entryHorizonIndex;
    result.hitValid = true;

    float lowerTravelMeters = 0.0;
    float upperTravelMeters = 0.0;
    uint lowerHorizonIndex = entryHorizonIndex;
    uint upperHorizonIndex = entryHorizonIndex;
    float hitRayDepthMeters = 0.0;

    const float effectiveShellDepthMeters = maximumShellDepthMeters * result.shellFadeWeight;
    if (effectiveShellDepthMeters > 1.0e-4 && entryRecessionMeters > 1.0e-4) {
        const uint clampedLinearSteps = clamp(linearStepCount, 4u, 8u);
        const uint clampedBinarySteps = clamp(binaryRefinementStepCount, 4u, 8u);
        const float inwardCosine = max(-dot(viewUnit, wallNormalUnit), 0.15);
        const float maximumRayTravelMeters = effectiveShellDepthMeters / inwardCosine;

        bool foundBracket = false;
        for (uint stepIndex = 1u; stepIndex <= clampedLinearSteps; ++stepIndex) {
            const float candidateTravelMeters =
                maximumRayTravelMeters * (float(stepIndex) / float(clampedLinearSteps));
            const float3 candidatePointMeters = entryPositionMeters + viewUnit * candidateTravelMeters;
            uint sampleHorizonIndex = 0u;
            const float sampleRecessionMeters =
                evaluateStratigraphicShellRecessionMeters(shellBlock, candidatePointMeters, sampleHorizonIndex) *
                result.shellFadeWeight;
            if (candidateTravelMeters * inwardCosine >= sampleRecessionMeters) {
                upperTravelMeters = candidateTravelMeters;
                upperHorizonIndex = sampleHorizonIndex;
                foundBracket = true;
                break;
            }
            lowerTravelMeters = candidateTravelMeters;
            lowerHorizonIndex = sampleHorizonIndex;
        }
        if (!foundBracket) {
            upperTravelMeters = maximumRayTravelMeters;
        }

        for (uint refinementIndex = 0u; refinementIndex < clampedBinarySteps; ++refinementIndex) {
            const float midpointTravelMeters = 0.5 * (lowerTravelMeters + upperTravelMeters);
            const float3 midpointPointMeters = entryPositionMeters + viewUnit * midpointTravelMeters;
            uint midpointHorizonIndex = 0u;
            const float midpointRecessionMeters =
                evaluateStratigraphicShellRecessionMeters(shellBlock, midpointPointMeters, midpointHorizonIndex) *
                result.shellFadeWeight;
            if (midpointTravelMeters * inwardCosine >= midpointRecessionMeters) {
                upperTravelMeters = midpointTravelMeters;
                upperHorizonIndex = midpointHorizonIndex;
            } else {
                lowerTravelMeters = midpointTravelMeters;
                lowerHorizonIndex = midpointHorizonIndex;
            }
        }

        result.hitPositionMeters = entryPositionMeters + viewUnit * upperTravelMeters;
        result.displacedRayDepthMeters = upperTravelMeters;
        hitRayDepthMeters = upperTravelMeters * inwardCosine;
        result.hitHorizonIndex = upperHorizonIndex;

        float3 analyticalNormalUnit = wallNormalUnit;
        if (lowerHorizonIndex != upperHorizonIndex) {
            const float3 beddingUpUnit = computeBeddingUpUnitNormal(shellBlock);
            analyticalNormalUnit = dot(viewUnit, beddingUpUnit) < 0.0 ? beddingUpUnit : -beddingUpUnit;
        } else {
            const float cleavageAmplitudeMeters = max(0.0, shellBlock.cleavageFrame.cleavageModulationParameters.x);
            const float primaryStrength = saturate(shellBlock.cleavageFrame.cleavageModulationParameters.z);
            if (cleavageAmplitudeMeters > 1.0e-5 && primaryStrength > 1.0e-5) {
                float3 orientedJointNormal = normalize(shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters.xyz);
                if (dot(orientedJointNormal, wallNormalUnit) < 0.0) {
                    orientedJointNormal = -orientedJointNormal;
                }
                analyticalNormalUnit = normalize(lerp(wallNormalUnit, orientedJointNormal, 0.5 * primaryStrength));
            }
        }
        result.surfaceUnitNormal = normalize(lerp(wallNormalUnit, analyticalNormalUnit, result.shellFadeWeight));
    }

    const StratigraphicHorizonRecord hitHorizon = shellBlock.horizons[result.hitHorizonIndex];
    const float wetDarkening = saturate(hitHorizon.wetnessDamageAndSharpness.x);
    const float poreSaturation = saturate(hitHorizon.wetnessDamageAndSharpness.y);
    const float moistureDarkeningScale = 1.0 - wetDarkening * poreSaturation;
    result.effectiveAlbedoRedGreenBlue = hitHorizon.dryReflectanceAndRoughness.xyz * moistureDarkeningScale;
    result.effectiveRoughness = clamp(hitHorizon.dryReflectanceAndRoughness.w * (1.0 - 0.35 * poreSaturation),
                                      0.05, 0.99);
    result.cementationFraction = saturate(hitHorizon.elevationRecessionAndCementation.w);
    result.overhangSelfShadowVisibility = evaluateOverhangSelfShadowVisibility(
        shellBlock, result.hitPositionMeters, hitRayDepthMeters, wallNormalUnit, result.surfaceUnitNormal, lightUnit,
        result.shellFadeWeight, shadowStepCount);
    return result;
}
