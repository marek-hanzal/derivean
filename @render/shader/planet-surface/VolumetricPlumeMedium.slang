#pragma once

#include "planet-surface/VolumetricPlumeCommon.slang"
#include "world/PhysicalBlackbodyCommon.slang"

struct PlumeMediumSample {
    float dustExtinctionPerMeter;
    float3 emissionRadiance;
};

// Per-fragment hoisted parameters and precomputed blackbody radiance (zero pow/exp inside raymarch loop).
struct PlumeEvaluationParameters {
    uint plumeKind;
    float safeRadius;
    float ageSeconds;
    float dustDensityScale;
    float seedOffset;
    float boxHalfHorizontal;
    float boxTopHeight;
    float plasmaPhase;
    float plasmaRadius;
    float curtainFade;
    float currentHeight;
    float baseRadius;
    float wallThickness;
    float surgeRadius;
    float surgeHeight;
    float hotCurtainPhase;
    float liquidGlowPhase;
    float rockfallFade;
    float rockfallRadius;
    float fissureFade;
    float fissureHalfStrike;
    float fissureHalfCross;
    float3 plasmaBlackbodyColor;
    float3 warmCurtainBlackbodyColor;
};

PlumeEvaluationParameters preparePlumeEvaluationParameters(uint plumeKind, float radiusMeters, float heightMeters,
                                                           float ageSeconds, float lifetimeSeconds,
                                                           float peakTemperatureKelvin,
                                                           float emergentMeltTemperatureKelvin,
                                                           float gravityMetersPerSecondSquared,
                                                           float atmosphericPressureScale, float dustDensityScale,
                                                           float seedOffset, float3 boxMaximumMeters) {
    PlumeEvaluationParameters parameters;
    parameters.plumeKind = plumeKind;
    parameters.safeRadius = max(radiusMeters, 1.0);
    const float safeHeight = max(heightMeters, 1.0);
    parameters.ageSeconds = ageSeconds;
    const float normalizedAge = saturate(ageSeconds / max(lifetimeSeconds, 0.1));
    parameters.dustDensityScale = dustDensityScale;
    parameters.seedOffset = seedOffset;
    parameters.boxHalfHorizontal = max(max(boxMaximumMeters.x, boxMaximumMeters.z), 1.0);
    parameters.boxTopHeight = max(boxMaximumMeters.y, 1.0);

    const float gravityScale = pow(9.81 / max(gravityMetersPerSecondSquared, 0.5), 0.25);
    const float atmosphereHold = saturate(atmosphericPressureScale * 0.45);
    const float sqrtNormalizedAge = sqrt(normalizedAge);

    parameters.plasmaPhase = 1.0 - smoothstep(0.06, 0.62, ageSeconds);
    parameters.plasmaRadius = parameters.safeRadius * (0.28 + 0.82 * sqrt(saturate(ageSeconds / 0.35)));
    const float curtainOnset = smoothstep(0.02, 0.14, ageSeconds);
    const float curtainSettle = 1.0 - smoothstep(0.55 + 0.25 * atmosphereHold, 1.0, normalizedAge);
    parameters.curtainFade = curtainOnset * curtainSettle;
    const float ballisticArc = max(0.18, 4.0 * normalizedAge * (1.0 - 0.72 * normalizedAge) * gravityScale);
    parameters.currentHeight =
        (plumeKind == 0u)
            ? (safeHeight * clamp(ballisticArc + 0.25 * atmosphereHold, 0.20, 1.25))
            : ((plumeKind == 1u) ? (safeHeight * (0.35 + 0.65 * sin(min(normalizedAge * 2.1, 1.57))))
                                 : (safeHeight * (0.32 + 0.68 * sqrtNormalizedAge)));
    parameters.baseRadius = parameters.safeRadius * (0.36 + 0.95 * pow(max(normalizedAge, 1.0e-4), 0.62));
    parameters.wallThickness = parameters.safeRadius * (0.24 + 0.22 * normalizedAge);
    parameters.surgeRadius = parameters.safeRadius * (0.48 + 1.28 * pow(max(normalizedAge, 1.0e-4), 0.55));
    parameters.surgeHeight = safeHeight * (0.28 + 0.10 * normalizedAge);
    parameters.hotCurtainPhase = 1.0 - smoothstep(0.15, 1.35, ageSeconds);
    parameters.liquidGlowPhase =
        emergentMeltTemperatureKelvin > 600.0 ? (1.0 - smoothstep(0.25, 0.92, normalizedAge)) : 0.0;
    parameters.rockfallFade = smoothstep(0.0, 0.35, ageSeconds) * (1.0 - smoothstep(0.52, 1.0, normalizedAge));
    parameters.rockfallRadius = parameters.safeRadius * (0.45 + 0.92 * sqrtNormalizedAge);
    parameters.fissureFade = smoothstep(0.0, 0.25, ageSeconds) * (1.0 - smoothstep(0.58, 1.0, normalizedAge));
    parameters.fissureHalfStrike = parameters.safeRadius * (0.95 + 0.15 * normalizedAge);
    parameters.fissureHalfCross = max(0.24 * parameters.safeRadius, 1.8) * (0.55 + 0.85 * sqrtNormalizedAge);

    const float safePeakTemperatureKelvin = max(peakTemperatureKelvin, 0.0);
    const float safeEmergentMeltTemperatureKelvin = max(emergentMeltTemperatureKelvin, 0.0);
    const float plasmaTemperatureKelvin =
        safePeakTemperatureKelvin > 0.0
            ? (safePeakTemperatureKelvin * (0.28 + 0.72 * saturate(parameters.plasmaPhase * 0.95)))
            : 0.0;
    parameters.plasmaBlackbodyColor =
        (plumeKind == 0u && parameters.plasmaPhase > 0.002 && plasmaTemperatureKelvin > 550.0)
            ? computePhysicalBlackbodyLinearColor(plasmaTemperatureKelvin)
            : float3(0.0, 0.0, 0.0);
    const float impactCurtainPeakKelvin = min(safePeakTemperatureKelvin * 0.52, 1850.0);
    const float impactCurtainTemperatureKelvin =
        impactCurtainPeakKelvin * (0.44 + 0.56 * parameters.hotCurtainPhase);
    const float impactWarmTemperatureKelvin =
        max(impactCurtainTemperatureKelvin, safeEmergentMeltTemperatureKelvin * parameters.liquidGlowPhase);
    const float warmTemperatureKelvin = (plumeKind == 0u)
                                            ? impactWarmTemperatureKelvin
                                            : ((plumeKind == 2u) ? safeEmergentMeltTemperatureKelvin : 0.0);
    parameters.warmCurtainBlackbodyColor =
        (warmTemperatureKelvin > 580.0) ? computePhysicalBlackbodyLinearColor(warmTemperatureKelvin) : float3(0.0, 0.0, 0.0);
    return parameters;
}

PlumeMediumSample evaluatePlumeMediumAtLocalPoint(float3 localPointMeters, PlumeEvaluationParameters parameters,
                                                  bool sampleTurbulence) {
    PlumeMediumSample medium;
    medium.dustExtinctionPerMeter = 0.0;
    medium.emissionRadiance = float3(0.0, 0.0, 0.0);

    const float horizontalDistance = length(localPointMeters.xz);
    // Strict interior containment fade (0.68 -> 0.95) makes hard bounding-box clipping mathematically impossible.
    const float boxEdgeFade = (1.0 - smoothstep(0.68, 0.95, horizontalDistance / parameters.boxHalfHorizontal)) *
                              (1.0 - smoothstep(0.66, 0.94, localPointMeters.y / parameters.boxTopHeight));
    if (boxEdgeFade <= 1.0e-4) {
        return medium;
    }

    if (parameters.plumeKind == 0u) {
        if (parameters.plasmaPhase > 0.002) {
            const float3 plasmaDelta = (localPointMeters - float3(0.0, 0.32 * parameters.plasmaRadius, 0.0)) /
                                       max(parameters.plasmaRadius, 0.5);
            const float plasmaDistance = length(plasmaDelta);
            if (plasmaDistance < 1.30) {
                const float coreTurbulence =
                    sampleTurbulence
                        ? sampleVolumetricTurbulence3D(localPointMeters * (2.6 / parameters.safeRadius) -
                                                           float3(0.0, parameters.ageSeconds * 2.5, 0.0),
                                                       parameters.seedOffset)
                        : 0.5;
                const float coreWeight =
                    saturate(1.0 - smoothstep(0.15, 1.15, plasmaDistance + (coreTurbulence - 0.5) * 0.55)) *
                    parameters.plasmaPhase * boxEdgeFade;
                medium.emissionRadiance +=
                    parameters.plasmaBlackbodyColor * (coreWeight * (2.35 / max(parameters.safeRadius * 0.18, 1.0)));
            }
        }

        const float normalizedHeight = localPointMeters.y / max(parameters.currentHeight, 1.0);
        if (parameters.curtainFade > 0.001 && normalizedHeight > -0.18 && normalizedHeight < 1.15) {
            const float coneRadiusAtHeight = parameters.baseRadius + max(localPointMeters.y, 0.0) * 0.80;
            const float rawShellDelta = abs(horizontalDistance - coneRadiusAtHeight) / max(parameters.wallThickness, 0.5);
            const float rawSurgeRadial = horizontalDistance / max(parameters.surgeRadius, 1.0);
            if (rawShellDelta < 1.65 || (rawSurgeRadial < 1.35 && localPointMeters.y < parameters.surgeHeight * 1.25)) {
                const float billow =
                    sampleTurbulence
                        ? sampleVolumetricTurbulence3D(localPointMeters * (3.6 / parameters.safeRadius) -
                                                           float3(0.0, parameters.ageSeconds * 1.65, 0.0),
                                                       parameters.seedOffset + 0.31)
                        : 0.52;
                // Strongly warp both shell radius and cloud height with 3-octave 3D turbulence for organic billowing lobes.
                const float warpedShellDelta = rawShellDelta + (billow - 0.5) * 0.92;
                const float warpedHeight = normalizedHeight + (billow - 0.5) * 0.30;
                const float verticalEnvelope =
                    smoothstep(-0.14, 0.08, warpedHeight) * (1.0 - smoothstep(0.48, 0.94, warpedHeight));
                const float coneMask = (1.0 - smoothstep(0.18, 1.05, warpedShellDelta)) * verticalEnvelope;

                const float surgeRadial = 1.0 - smoothstep(0.32, 1.06, rawSurgeRadial + (billow - 0.5) * 0.42);
                const float surgeVertical =
                    smoothstep(-0.12, 0.05, localPointMeters.y / parameters.surgeHeight) *
                    (1.0 - smoothstep(0.38, 0.94, (localPointMeters.y / parameters.surgeHeight) + (billow - 0.5) * 0.32));
                const float baseEnvelope = max(coneMask, 0.82 * surgeRadial * surgeVertical) * boxEdgeFade;
                const float shaped = saturate((baseEnvelope * (0.35 + 1.25 * billow) - 0.16) * 1.85);
                medium.dustExtinctionPerMeter =
                    shaped * parameters.dustDensityScale * parameters.curtainFade * (3.4 / max(parameters.safeRadius, 3.0));
                if (sampleTurbulence && (parameters.hotCurtainPhase > 0.01 || parameters.liquidGlowPhase > 0.01)) {
                    const float innerWarmMask = saturate(1.0 - horizontalDistance / max(parameters.baseRadius * 1.25, 1.0)) *
                                                (1.0 - smoothstep(0.20, 0.70, normalizedHeight));
                    const float warmWeight = max(parameters.hotCurtainPhase * innerWarmMask,
                                                 0.72 * parameters.liquidGlowPhase * surgeRadial * surgeVertical);
                    if (warmWeight > 0.01 && shaped > 0.01) {
                        medium.emissionRadiance += parameters.warmCurtainBlackbodyColor *
                                                   (shaped * warmWeight * (0.42 / max(parameters.safeRadius * 0.25, 1.0)));
                    }
                }
            }
        }
    } else if (parameters.plumeKind == 1u) {
        const float3 normalizedPosition =
            float3(localPointMeters.x / parameters.rockfallRadius,
                   (localPointMeters.y - 0.28 * parameters.currentHeight) / max(0.58 * parameters.currentHeight, 1.0),
                   localPointMeters.z / parameters.rockfallRadius);
        const float radial = length(normalizedPosition);
        if (parameters.rockfallFade > 0.002 && radial < 1.32) {
            const float billow =
                sampleTurbulence
                    ? sampleVolumetricTurbulence3D(localPointMeters * (3.6 / parameters.safeRadius) -
                                                       float3(0.0, parameters.ageSeconds * 0.85, 0.0),
                                                   parameters.seedOffset + 0.47)
                    : 0.52;
            const float densityMask =
                saturate((1.0 - smoothstep(0.18, 1.10, radial + (billow - 0.5) * 0.75)) * 1.55) * boxEdgeFade;
            medium.dustExtinctionPerMeter =
                densityMask * parameters.rockfallFade * parameters.dustDensityScale * (3.8 / max(parameters.safeRadius, 2.5));
        }
    } else {
        // Wispy lofted fissure vapor/dust ribbon: thin and slightly elevated so the crisp 0.25 m carved glowing crack shines through.
        const float normalizedAlong = abs(localPointMeters.x) / max(parameters.fissureHalfStrike, 1.0);
        const float normalizedCross = abs(localPointMeters.z) / max(parameters.fissureHalfCross, 0.8);
        const float normalizedHeight = localPointMeters.y / max(parameters.currentHeight, 1.0);
        if (parameters.fissureFade > 0.002 && normalizedAlong < 1.08 && normalizedCross < 1.15 &&
            normalizedHeight > 0.04 && normalizedHeight < 1.05) {
            const float ribbonShape = (1.0 - smoothstep(0.45, 1.02, normalizedAlong)) *
                                      (1.0 - smoothstep(0.12, 1.02, normalizedCross)) *
                                      smoothstep(0.04, 0.24, normalizedHeight) *
                                      (1.0 - smoothstep(0.42, 0.98, normalizedHeight)) * boxEdgeFade;
            if (ribbonShape > 0.004) {
                const float billow =
                    sampleTurbulence
                        ? sampleVolumetricTurbulence3D(
                              localPointMeters * (4.2 / max(parameters.fissureHalfCross * 2.0, 2.0)) -
                                  float3(0.0, parameters.ageSeconds * 1.25, 0.0),
                              parameters.seedOffset + 0.63)
                        : 0.52;
                const float shaped = saturate((ribbonShape * (0.30 + 1.25 * billow) - 0.16) * 1.55);
                medium.dustExtinctionPerMeter =
                    shaped * parameters.fissureFade * parameters.dustDensityScale * (0.85 / max(parameters.fissureHalfCross, 1.5));
                if (sampleTurbulence && dot(parameters.warmCurtainBlackbodyColor, float3(1.0, 1.0, 1.0)) > 0.0) {
                    const float underGlow = (1.0 - smoothstep(0.06, 0.58, normalizedHeight)) * shaped * parameters.fissureFade;
                    medium.emissionRadiance +=
                        parameters.warmCurtainBlackbodyColor * (underGlow * (0.18 / max(parameters.fissureHalfCross, 1.2)));
                }
            }
        }
    }
    return medium;
}
