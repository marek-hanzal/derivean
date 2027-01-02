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
    const float cassiniGapOffsetScaled = (ringNormalizedRadius - 1.94) / 0.14;
    const float cassiniGapFactor = 1.0 - 0.35 * exp(-(cassiniGapOffsetScaled * cassiniGapOffsetScaled));
    return 0.32 * innerRingEdge * outerRingEdge * cassiniGapFactor;
}

float3 evaluateSolarSystemPlanets(float3 skyDirection, float pixelAngleRadians, SolarSystemSkyLayout solarSystem) {
    // Fast first pass: 7 dot products build a hit bitmask so >99.9% of sky pixels skip all planet shading
    // and Metal never unrolls 7 copies of the planet/ring body across the fragment shader.
    uint hitMask = 0u;
    [unroll]
    for (uint planetIndex = 0u; planetIndex < 7u; ++planetIndex) {
        const float4 directionAndRadius = solarSystem.planetDirectionAndAngularRadius[planetIndex];
        if (directionAndRadius.w > 0.0 && dot(skyDirection, directionAndRadius.xyz) >= 0.9980) {
            hitMask |= (1u << planetIndex);
        }
    }
    if (hitMask == 0u) {
        return float3(0.0, 0.0, 0.0);
    }

    float3 totalRadiance = float3(0.0, 0.0, 0.0);
    [loop]
    for (uint planetIndex = 0u; planetIndex < 7u; ++planetIndex) {
        if ((hitMask & (1u << planetIndex)) == 0u) {
            continue;
        }
        const float4 directionAndRadius = solarSystem.planetDirectionAndAngularRadius[planetIndex];
        const float coreAngularRadius = directionAndRadius.w;
        const float3 planetDirection = directionAndRadius.xyz;
        const float alignment = dot(skyDirection, planetDirection);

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
        const float scaledCoreDistance = angularDistance / (0.68 * effectiveCoreRadius);
        const float gaussianCore = exp(-(scaledCoreDistance * scaledCoreDistance));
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
                const float localU = dot(tangentOffset, tangentAxisX) / angularDistance;
                const float localV = dot(tangentOffset, tangentAxisY) / angularDistance;
                // Diagonal 4-point diffraction spike: 0.5 + 0.5 * cos(4*az - pi/2) = 2*u^2*v^2*2 -> (2*u*v)^2.
                float fourPointSpike = 4.0 * localU * localU * localV * localV;
                fourPointSpike *= fourPointSpike;
                fourPointSpike *= fourPointSpike;
                fourPointSpike *= fourPointSpike;
                const float spikeDecay = exp(-angularDistance / max(aureoleScaleRadians * 0.72, pixelAngleRadians));
                const float centerFade = smoothstep(0.65 * effectiveCoreRadius, 1.6 * effectiveCoreRadius, angularDistance);
                radianceWeight += 0.055 * glintScale * glintScale * fourPointSpike * spikeDecay * centerFade * outerWindow;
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
