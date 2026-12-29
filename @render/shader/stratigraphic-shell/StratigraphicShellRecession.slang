// Authoritative Band B stratigraphic horizon recession, dual-joint cleavage gradient, and band-boundary fade helpers
// shared by Band B shell raymarching (Policarpo, Oliveira, and Comba 2005, ACM SIGGRAPH I3D 2005, pp. 155-162;
// docs/credits.md).
#pragma once

#include "stratigraphic-shell/StratigraphicShellBlock.slang"

float3 computeShellLocalPositionMeters(CompiledStratigraphicShellBlock shellBlock, float3 chartPositionMeters) {
    return float3(chartPositionMeters.x - shellBlock.referenceOriginAndDipGradients.x, chartPositionMeters.y,
                  chartPositionMeters.z - shellBlock.referenceOriginAndDipGradients.y);
}

float evaluateStratigraphicElevationMeters(CompiledStratigraphicShellBlock shellBlock, float3 chartPositionMeters) {
    const float3 localPositionMeters = computeShellLocalPositionMeters(shellBlock, chartPositionMeters);
    return localPositionMeters.y + shellBlock.referenceOriginAndDipGradients.z * localPositionMeters.x +
           shellBlock.referenceOriginAndDipGradients.w * localPositionMeters.z;
}

float3 computeBeddingUpUnitNormal(CompiledStratigraphicShellBlock shellBlock) {
    return normalize(float3(shellBlock.referenceOriginAndDipGradients.z, 1.0,
                            shellBlock.referenceOriginAndDipGradients.w));
}

uint locateStratigraphicHorizonIndex(CompiledStratigraphicShellBlock shellBlock, float stratigraphicElevationMeters) {
    const uint clampedCount = min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    if (clampedCount <= 1u || stratigraphicElevationMeters < shellBlock.horizons[0u].elevationRecessionAndCementation.x) {
        return 0u;
    }
    for (uint horizonIndex = 0u; horizonIndex < clampedCount; ++horizonIndex) {
        if (stratigraphicElevationMeters <= shellBlock.horizons[horizonIndex].elevationRecessionAndCementation.y) {
            return horizonIndex;
        }
    }
    return clampedCount - 1u;
}

float evaluateSingleJointSetPhaseFraction(float3 localPositionMeters, float4 jointNormalAndSpacing,
                                          float anchorPhaseOffset) {
    const float spacingMeters = max(jointNormalAndSpacing.w, 1.0e-3);
    return frac(anchorPhaseOffset + dot(localPositionMeters, jointNormalAndSpacing.xyz) / spacingMeters);
}

float evaluateSingleJointSetRecessionMeters(float3 localPositionMeters, float4 jointNormalAndSpacing,
                                            float anchorPhaseOffset, float cleavageAmplitudeMeters,
                                            float jointStrength) {
    if (cleavageAmplitudeMeters <= 1.0e-5 || jointStrength <= 1.0e-5) {
        return 0.0;
    }
    const float phaseFraction =
        evaluateSingleJointSetPhaseFraction(localPositionMeters, jointNormalAndSpacing, anchorPhaseOffset);
    return cleavageAmplitudeMeters * jointStrength * abs(2.0 * phaseFraction - 1.0);
}

float3 evaluateSingleJointSetGradient(float3 localPositionMeters, float4 jointNormalAndSpacing, float anchorPhaseOffset,
                                      float cleavageAmplitudeMeters, float jointStrength) {
    if (cleavageAmplitudeMeters <= 1.0e-5 || jointStrength <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }
    const float spacingMeters = max(jointNormalAndSpacing.w, 1.0e-3);
    const float phaseFraction =
        evaluateSingleJointSetPhaseFraction(localPositionMeters, jointNormalAndSpacing, anchorPhaseOffset);
    const float centeredPhase = 2.0 * phaseFraction - 1.0;
    if (abs(centeredPhase) <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }
    const float flankSlope =
        (2.0 * cleavageAmplitudeMeters * jointStrength / spacingMeters) * (centeredPhase >= 0.0 ? 1.0 : -1.0);
    return jointNormalAndSpacing.xyz * flankSlope;
}

float evaluateStratigraphicShellRecessionMeters(CompiledStratigraphicShellBlock shellBlock, float3 chartPositionMeters,
                                                out uint resolvedHorizonIndex) {
    const float3 localPositionMeters = computeShellLocalPositionMeters(shellBlock, chartPositionMeters);
    const float stratigraphicElevationMeters = evaluateStratigraphicElevationMeters(shellBlock, chartPositionMeters);
    resolvedHorizonIndex = locateStratigraphicHorizonIndex(shellBlock, stratigraphicElevationMeters);
    const StratigraphicHorizonRecord activeHorizon = shellBlock.horizons[resolvedHorizonIndex];
    float recessionMeters = max(0.0, activeHorizon.elevationRecessionAndCementation.z);

    if ((shellBlock.blockFlags & stratigraphicShellBlockFlagShadingOnlyCleavageNormals) == 0u) {
        const float cleavageAmplitudeMeters = max(0.0, shellBlock.cleavageFrame.cleavageModulationParameters.x);
        recessionMeters += evaluateSingleJointSetRecessionMeters(
            localPositionMeters, shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters,
            shellBlock.primaryJointAnchorPhaseOffset, cleavageAmplitudeMeters,
            saturate(shellBlock.cleavageFrame.cleavageModulationParameters.z));
        recessionMeters += evaluateSingleJointSetRecessionMeters(
            localPositionMeters, shellBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters,
            shellBlock.secondaryJointAnchorPhaseOffset, cleavageAmplitudeMeters,
            saturate(shellBlock.cleavageFrame.cleavageModulationParameters.w));
    }

    const float notchDepthMeters = max(0.0, shellBlock.cleavageFrame.cleavageModulationParameters.y);
    const float partingSharpness = saturate(activeHorizon.wetnessDamageAndSharpness.w);
    if (notchDepthMeters > 1.0e-5 && partingSharpness > 1.0e-5) {
        const float bottomGapMeters = abs(stratigraphicElevationMeters - activeHorizon.elevationRecessionAndCementation.x);
        const float topGapMeters = abs(activeHorizon.elevationRecessionAndCementation.y - stratigraphicElevationMeters);
        const float partingWidthMeters = max(0.05, 0.25 * shellBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters.w);
        const float notchFactor = 1.0 - smoothstep(0.0, partingWidthMeters, min(bottomGapMeters, topGapMeters));
        recessionMeters += notchDepthMeters * partingSharpness * notchFactor;
    }

    return clamp(recessionMeters, 0.0, max(shellBlock.shellDepthAndTransitionMeters.x, 0.0));
}

float evaluateStratigraphicShellDistanceFade(CompiledStratigraphicShellBlock shellBlock,
                                             float distanceFromObserverMeters) {
    const float nearFade = smoothstep(shellBlock.shellDepthAndTransitionMeters.y,
                                      shellBlock.shellDepthAndTransitionMeters.z, distanceFromObserverMeters);
    const float farFade = 1.0 - smoothstep(shellBlock.shellDepthAndTransitionMeters.w,
                                           shellBlock.farTransitionAndElevationBoundsMeters.x,
                                           distanceFromObserverMeters);
    return saturate(nearFade * farFade);
}
