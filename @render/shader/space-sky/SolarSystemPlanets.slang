#pragma once

#include "space-sky/SpaceSkyLayout.slang"

// Evaluates the 7 major Solar System planets packed into SolarSystemSkyLayout (Mercury..Neptune).
// Renders crisp solid-angle-conserving planetary cores, subtle color-preserving optical aureoles
// and faint diffraction glints for bright planets (Venus, Jupiter, Mars, Saturn, Mercury), and a
// delicate tilted golden ring shimmer on Saturn oriented to Saturn's true J2000 rotational pole.

float evaluateSaturnRingShimmer(
    float3 planetDirection,
    float3 tangentOffset,
    float effectiveCoreRadiusRadians,
    float4 saturnRingNorthAndOpeningSine
) {
    const float3 rawRingAxis =
        saturnRingNorthAndOpeningSine.xyz - planetDirection * dot(saturnRingNorthAndOpeningSine.xyz, planetDirection);
    const float rawAxisLengthSquared = dot(rawRingAxis, rawRingAxis);
    if (rawAxisLengthSquared < 1.0e-6) {
        return 0.0;
    }
    const float3 ringMinorAxis = rawRingAxis * rsqrt(rawAxisLengthSquared);
    const float3 ringMajorAxis = cross(planetDirection, ringMinorAxis);
    const float majorOffset = dot(tangentOffset, ringMajorAxis);
    const float minorOffset = dot(tangentOffset, ringMinorAxis);
    const float ringAspectRatio = max(0.22, saturnRingNorthAndOpeningSine.w);
    const float ringNormalizedRadius =
        length(float2(majorOffset, minorOffset / ringAspectRatio)) / max(effectiveCoreRadiusRadians, 1.0e-5);
    const float innerRingEdge = smoothstep(1.15, 1.48, ringNormalizedRadius);
    const float outerRingEdge = 1.0 - smoothstep(2.15, 2.65, ringNormalizedRadius);
    const float cassiniGapFactor = 1.0 - 0.35 * exp(-pow((ringNormalizedRadius - 1.94) / 0.14, 2.0));
    return 0.32 * innerRingEdge * outerRingEdge * cassiniGapFactor;
}

float3 evaluateSolarSystemPlanets(float3 skyDirection, float pixelAngleRadians, SolarSystemSkyLayout solarSystem) {
    float3 totalRadiance = float3(0.0, 0.0, 0.0);

    for (uint planetIndex = 0u; planetIndex < 7u; ++planetIndex) {
        const float4 directionAndRadius = solarSystem.planetDirectionAndAngularRadius[planetIndex];
        const float coreAngularRadius = directionAndRadius.w;
        if (coreAngularRadius <= 0.0) {
            continue;
        }
        const float3 planetDirection = directionAndRadius.xyz;
        const float alignment = dot(skyDirection, planetDirection);
        // Fast bounding cone rejection (~3.6 degrees): skips >99.9% of sky pixels in 1 dot product.
        if (alignment < 0.9980) {
            continue;
        }

        const float4 colorAndGlint = solarSystem.planetColorAndGlintScale[planetIndex];
        const float3 planetColor = colorAndGlint.rgb;
        const float glintScale = colorAndGlint.w;
        const float3 tangentOffset = skyDirection - planetDirection * alignment;
        const float angularDistance = length(tangentOffset);

        const float effectiveCoreRadius = max(coreAngularRadius, 0.72 * pixelAngleRadians);
        const float radiusRatio = coreAngularRadius / effectiveCoreRadius;
        const float solidAngleScale = max(0.45, radiusRatio * radiusRatio);

        // Crisp astronomical planetary disc + luminous central core.
        const float discProfile =
            1.0 - smoothstep(0.65 * effectiveCoreRadius, 1.38 * effectiveCoreRadius, angularDistance);
        const float gaussianCore = exp(-pow(angularDistance / (0.68 * effectiveCoreRadius), 2.0));
        float radianceWeight = (0.56 * discProfile + 0.68 * gaussianCore) * solidAngleScale;

        // Soft color-preserving optical aureole + delicate crisp 4-point diffraction glint for bright planets.
        const float aureoleScaleRadians = coreAngularRadius * (2.0 + 2.1 * glintScale);
        const float outerWindow = 1.0 - smoothstep(aureoleScaleRadians * 2.2, aureoleScaleRadians * 3.8, angularDistance);
        if (outerWindow > 0.0 && glintScale > 0.05) {
            const float smoothAureole =
                0.18 * glintScale * outerWindow /
                pow(1.0 + angularDistance / max(aureoleScaleRadians * 0.42, pixelAngleRadians), 2.85);
            radianceWeight += smoothAureole;

            if (glintScale > 0.34 && angularDistance > 1.0e-6) {
                const float3 referenceUp = abs(planetDirection.y) < 0.92 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
                const float3 tangentAxisX = normalize(cross(referenceUp, planetDirection));
                const float3 tangentAxisY = cross(planetDirection, tangentAxisX);
                const float localAzimuth = atan2(dot(tangentOffset, tangentAxisY), dot(tangentOffset, tangentAxisX));
                const float fourPointSpike = pow(saturate(0.5 + 0.5 * cos(4.0 * localAzimuth + 0.785398)), 22.0);
                const float spikeDecay = exp(-angularDistance / max(aureoleScaleRadians * 0.72, pixelAngleRadians));
                const float centerFade = smoothstep(0.65 * effectiveCoreRadius, 1.6 * effectiveCoreRadius, angularDistance);
                radianceWeight += 0.050 * glintScale * glintScale * fourPointSpike * spikeDecay * centerFade * outerWindow;
            }
        }

        // Saturn (index 4): subtle warm tilted ring shimmer aligned with Saturn's real rotational axis.
        if (planetIndex == 4u) {
            const float ringContribution = evaluateSaturnRingShimmer(
                planetDirection, tangentOffset, effectiveCoreRadius, solarSystem.saturnRingNorthAndOpeningSine);
            totalRadiance += planetColor * float3(1.04, 0.94, 0.78) * (ringContribution * solidAngleScale);
        }

        totalRadiance += planetColor * radianceWeight;
    }

    return totalRadiance;
}
