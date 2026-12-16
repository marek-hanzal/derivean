#pragma once

#include "space-sky/SpaceSkyLayout.slang"

// Evaluates subtle ecliptic Zodiacal Light (Leinert et al. 1998) and the physically orbiting
// periodic Great Comet (crisp turquoise-white coma, straight anti-sunward cyan-blue Type I CO+
// ion tail, and gently curved trailing warm-white Type II dust tail).

float3 evaluateZodiacalLight(float3 skyDirection, float3 sunDirection, SolarSystemSkyLayout solarSystem) {
    const float zodiacalScale = solarSystem.eclipticNorthAndZodiacalScale.w;
    if (zodiacalScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 eclipticNorth = solarSystem.eclipticNorthAndZodiacalScale.xyz;
    const float sineEclipticLatitude = clamp(dot(skyDirection, eclipticNorth), -1.0, 1.0);
    const float absoluteSineLatitude = abs(sineEclipticLatitude);
    if (absoluteSineLatitude > 0.65) {
        return float3(0.0, 0.0, 0.0);
    }

    const float absoluteEclipticLatitudeRadians = asin(absoluteSineLatitude);
    const float solarElongationRadians = acos(clamp(dot(skyDirection, sunDirection), -1.0, 1.0));
    const float latitudeScaleRadians = lerp(0.145, 0.275, saturate(solarElongationRadians / 2.2));
    const float latitudeProfile = exp(-pow(absoluteEclipticLatitudeRadians / latitudeScaleRadians, 1.55));

    // Gently fade out inside the 14-degree solar glare core so Zodiacal Light never interferes with
    // solar eclipse corona measurements while softly brightening along the twilight ecliptic cone.
    const float innerSolarFade = smoothstep(0.24, 0.44, solarElongationRadians);
    const float sunwardPyramid = innerSolarFade / (0.38 + pow(solarElongationRadians / 0.62, 2.0));
    static const float zodiacalPi = 3.14159265359;
    const float gegenscheinOffset = zodiacalPi - solarElongationRadians;
    const float gegenscheinGlow = 0.055 * exp(-pow(gegenscheinOffset / 0.24, 2.0));

    const float brightness = 0.0085 * zodiacalScale * latitudeProfile * (sunwardPyramid + gegenscheinGlow);
    return float3(0.90, 0.94, 0.99) * brightness;
}

float3 evaluatePeriodicGreatComet(float3 skyDirection, float pixelAngleRadians, SolarSystemSkyLayout solarSystem) {
    const float activityIntensity = solarSystem.cometDustTailAxisAndIntensity.w;
    const float comaRadiusRadians = solarSystem.cometDirectionAndComaRadius.w;
    if (activityIntensity <= 0.0 || comaRadiusRadians <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 cometDirection = solarSystem.cometDirectionAndComaRadius.xyz;
    const float tailLengthRadians = solarSystem.cometIonTailAxisAndLength.w;
    const float maximumConeRadians = min(tailLengthRadians * 1.25 + comaRadiusRadians * 4.5, 0.55);
    const float alignment = dot(skyDirection, cometDirection);
    if (alignment < cos(maximumConeRadians)) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 tangentOffset = skyDirection - cometDirection * alignment;
    const float angularDistance = length(tangentOffset);
    const float effectiveComaRadius = max(comaRadiusRadians, 1.15 * pixelAngleRadians);

    // 1. Bright pseudo-nucleus and soft C2 turquoise-white coma.
    const float nucleusSigma = max(0.32 * effectiveComaRadius, 0.75 * pixelAngleRadians);
    const float nucleusCore = 1.65 / (1.0 + pow(angularDistance / nucleusSigma, 2.35));
    const float innerComa = 0.28 * exp(-angularDistance / (effectiveComaRadius * 1.15));
    const float outerComa = 0.065 * exp(-angularDistance / (effectiveComaRadius * 2.8));
    float3 cometRadiance =
        float3(1.00, 0.97, 0.91) * nucleusCore +
        float3(0.68, 0.93, 0.98) * innerComa +
        float3(0.46, 0.84, 0.96) * outerComa;

    if (tailLengthRadians > 1.0e-4) {
        const float3 ionTailAxis = solarSystem.cometIonTailAxisAndLength.xyz;
        const float3 dustTailAxis = solarSystem.cometDustTailAxisAndIntensity.xyz;

        // 2. Straight cyan-blue CO+ Type I ion tail pointing strictly away from the Sun.
        const float alongIonRadians = dot(tangentOffset, ionTailAxis);
        if (alongIonRadians > -effectiveComaRadius && alongIonRadians < tailLengthRadians * 1.15) {
            const float acrossIonRadians = length(tangentOffset - ionTailAxis * alongIonRadians);
            const float normalizedIonPosition = saturate(alongIonRadians / tailLengthRadians);
            const float ionHalfWidth =
                max(0.42 * effectiveComaRadius, 0.42 * effectiveComaRadius + 0.052 * tailLengthRadians * normalizedIonPosition);
            const float ionStartWindow = smoothstep(-0.55 * effectiveComaRadius, 0.75 * effectiveComaRadius, alongIonRadians);
            const float ionEndWindow = 1.0 - smoothstep(0.62, 1.02, normalizedIonPosition);
            const float ionCrossProfile = exp(-pow(acrossIonRadians / ionHalfWidth, 1.85));
            const float plasmaRayShimmer =
                0.84 + 0.16 * cos((acrossIonRadians / max(ionHalfWidth, 1.0e-4)) * 5.2 + normalizedIonPosition * 3.0);
            const float ionTailStrength =
                0.095 * ionStartWindow * ionEndWindow * exp(-2.35 * normalizedIonPosition) * ionCrossProfile * plasmaRayShimmer;
            cometRadiance += float3(0.30, 0.68, 1.08) * ionTailStrength;
        }

        // 3. Gently curved warm-white Type II dust tail fanning toward the trailing orbital path.
        const float3 rawLagVector = dustTailAxis - ionTailAxis * dot(dustTailAxis, ionTailAxis);
        const float rawLagLengthSquared = dot(rawLagVector, rawLagVector);
        const float3 fallbackPerpendicular = cross(cometDirection, ionTailAxis);
        const float3 dustLagAxis =
            rawLagLengthSquared > 1.0e-5 ? (rawLagVector * rsqrt(rawLagLengthSquared)) : normalize(fallbackPerpendicular);
        const float3 dustBaseAxis = normalize(lerp(ionTailAxis, dustTailAxis, 0.30));
        const float dustTailLength = tailLengthRadians * 0.78;
        const float alongDustRadians = dot(tangentOffset, dustBaseAxis);
        if (alongDustRadians > -effectiveComaRadius && alongDustRadians < dustTailLength * 1.12) {
            const float normalizedDustPosition = saturate(alongDustRadians / max(dustTailLength, 1.0e-4));
            const float curveDeflectionRadians = 0.16 * dustTailLength * normalizedDustPosition * normalizedDustPosition;
            const float3 spinePoint = dustBaseAxis * alongDustRadians + dustLagAxis * curveDeflectionRadians;
            const float dustDistanceFromSpine = length(tangentOffset - spinePoint);
            const float dustHalfWidth =
                0.75 * effectiveComaRadius + 0.135 * dustTailLength * (0.18 + normalizedDustPosition);
            const float dustStartWindow =
                smoothstep(-0.65 * effectiveComaRadius, 0.85 * effectiveComaRadius, alongDustRadians);
            const float dustEndWindow = 1.0 - smoothstep(0.55, 1.02, normalizedDustPosition);
            const float dustTailStrength =
                0.068 * dustStartWindow * dustEndWindow * exp(-2.05 * normalizedDustPosition) *
                exp(-pow(dustDistanceFromSpine / dustHalfWidth, 1.75));
            cometRadiance += float3(1.00, 0.93, 0.79) * dustTailStrength;
        }
    }

    return cometRadiance * activityIntensity;
}
