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

    // Fast accurate polynomial asin(x) on [0, 0.65] (< 0.001 rad error) avoiding transcendental asin/pow.
    const float sineSquared = absoluteSineLatitude * absoluteSineLatitude;
    const float absoluteEclipticLatitudeRadians =
        absoluteSineLatitude * (1.0 + sineSquared * (0.166667 + 0.075 * sineSquared));
    const float cosineElongation = clamp(dot(skyDirection, sunDirection), -1.0, 1.0);
    const float solarElongationRadians = acos(cosineElongation);
    const float latitudeScaleRadians = lerp(0.145, 0.275, saturate(solarElongationRadians * 0.454545));
    const float latitudeRatio = absoluteEclipticLatitudeRadians / latitudeScaleRadians;
    const float latitudeProfile = exp(-latitudeRatio * sqrt(latitudeRatio));

    // Gently fade out inside the 14-degree solar glare core so Zodiacal Light never interferes with
    // solar eclipse corona measurements while softly brightening along the twilight ecliptic cone.
    const float innerSolarFade = smoothstep(0.24, 0.44, solarElongationRadians);
    const float scaledElongation = solarElongationRadians * 1.612903;
    const float sunwardPyramid = innerSolarFade / (0.38 + scaledElongation * scaledElongation);
    static const float zodiacalPi = 3.14159265359;
    float gegenscheinGlow = 0.0;
    if (cosineElongation < -0.75) {
        const float gegenscheinScaled = (zodiacalPi - solarElongationRadians) * 4.166667;
        gegenscheinGlow = 0.055 * exp(-gegenscheinScaled * gegenscheinScaled);
    }

    const float brightness = 0.0085 * zodiacalScale * latitudeProfile * (sunwardPyramid + gegenscheinGlow);
    const float hadeanWarmth = saturate(solarSystem.zodiacalWarmthAndSupernovaPhase.x);
    const float3 zodiacalTint = lerp(float3(0.90, 0.94, 0.99), float3(1.06, 0.91, 0.72), 0.72 * hadeanWarmth);
    return zodiacalTint * brightness;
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
    const float nucleusRatio = angularDistance / nucleusSigma;
    const float nucleusCore = 1.65 / (1.0 + nucleusRatio * nucleusRatio * sqrt(max(nucleusRatio, 1.0e-4)));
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
            const float ionCrossRatio = acrossIonRadians / ionHalfWidth;
            const float ionCrossProfile = exp(-ionCrossRatio * ionCrossRatio);
            const float ionTailStrength =
                0.095 * ionStartWindow * ionEndWindow * exp(-2.35 * normalizedIonPosition) * ionCrossProfile;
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
            const float dustCrossRatio = dustDistanceFromSpine / dustHalfWidth;
            const float dustTailStrength =
                0.068 * dustStartWindow * dustEndWindow * exp(-2.05 * normalizedDustPosition) *
                exp(-dustCrossRatio * dustCrossRatio);
            cometRadiance += float3(1.00, 0.93, 0.79) * dustTailStrength;
        }
    }

    return cometRadiance * activityIntensity;
}

// Ultra-lean Galactic Supernova / expanding SNR ring evaluator (1-dot-product early-out, minimal live registers):
// Since progenitors lie strictly in the Milky Way plane (|b| <= 6.5 deg), (-S.y, S.x, 0) and (0, 0, 1) form a
// 99.3%-orthonormal tangent frame with zero cross/normalize instructions.
float3 evaluateGalacticSupernova(float3 unitGalactic, float pixelAngleRadians, SolarSystemSkyLayout solarSystem) {
    const float3 supernovaDirection = solarSystem.supernovaGalacticDirectionAndIntensity.xyz;
    const float remnantRadiusRadians = solarSystem.supernovaColorAndRemnantRadius.w;
    const float maximumConeRadians = min(max(0.016, remnantRadiusRadians * 1.48 + 0.008), 0.12);
    const float alignment = dot(unitGalactic, supernovaDirection);
    if (alignment < (1.0 - 0.5 * maximumConeRadians * maximumConeRadians)) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 tangentOffset = unitGalactic - supernovaDirection * alignment;
    const float angularDistance = length(tangentOffset);
    const float safePixelAngle = max(pixelAngleRadians, 1.0e-5);
    const float inverseDistance = 1.0 / max(angularDistance, 1.0e-6);
    const float cosineAzimuth =
        clamp((tangentOffset.y * supernovaDirection.x - tangentOffset.x * supernovaDirection.y) * inverseDistance, -1.0, 1.0);
    const float cosineTriple = cosineAzimuth * (4.0 * cosineAzimuth * cosineAzimuth - 3.0);

    float3 radiance = float3(0.0, 0.0, 0.0);
    const float outburstIntensity = solarSystem.zodiacalWarmthAndSupernovaPhase.y;
    if (outburstIntensity > 0.0) {
        const float radialPixels = angularDistance / safePixelAngle;
        const float haloCutoff = clamp(0.0085 / safePixelAngle, 4.5, 11.0);
        if (radialPixels < haloCutoff) {
            const float tail = 1.0 - (radialPixels * radialPixels) / (haloCutoff * haloCutoff);
            const float coreRatio = radialPixels / max(0.85, 0.00105 / safePixelAngle);
            const float moffatScale = max(1.45, 0.00195 / safePixelAngle);
            const float moffatBase = 1.0 + (radialPixels / moffatScale) * (radialPixels / moffatScale);
            float lobe = cosineTriple * cosineTriple;
            lobe *= lobe;
            lobe *= lobe;
            lobe *= lobe;
            const float weight =
                exp(-0.5 * coreRatio * coreRatio) +
                (tail * tail) * (0.30 * rsqrt(moffatBase) / moffatBase +
                                 0.085 * lobe * exp(-radialPixels / (moffatScale * 2.8)) *
                                     smoothstep(0.45, 1.45, radialPixels));
            radiance += solarSystem.supernovaColorAndRemnantRadius.rgb * (outburstIntensity * weight);
        }
    }

    const float remnantIntensity = solarSystem.zodiacalWarmthAndSupernovaPhase.z;
    if (remnantIntensity > 0.0 && remnantRadiusRadians > 1.0e-4) {
        // Zero-trig algebraic harmonics in (cosineAzimuth, sineAzimuth, cosineTriple) so both
        // ThermalGlobe.frag and PlanetSurfaceSky.frag stay below the GPU register occupancy cliff.
        const float sineAzimuth = clamp(tangentOffset.z * inverseDistance, -1.0, 1.0);
        const float effectiveRadius = remnantRadiusRadians *
            (1.0 + 0.058 * cosineAzimuth - 0.044 * (2.0 * cosineAzimuth * sineAzimuth) + 0.024 * cosineTriple);
        const float inverseThickness = 1.0 / max(effectiveRadius * 0.095, 1.30 * safePixelAngle);
        const float outerFilament =
            saturate(0.30 + 0.52 * (cosineAzimuth * cosineAzimuth - sineAzimuth * sineAzimuth) +
                     0.42 * cosineTriple + 0.34 * sineAzimuth) *
            (0.46 + 0.54 * saturate(0.55 + 0.45 * (0.72 * cosineAzimuth + 0.62 * sineAzimuth)));
        const float innerFilament =
            saturate(0.34 - 0.48 * (2.0 * cosineAzimuth * sineAzimuth) - 0.36 * cosineTriple + 0.34 * cosineAzimuth);
        const float outerDelta = (angularDistance - effectiveRadius * 1.03) * inverseThickness * 1.22;
        const float innerDelta = (angularDistance - effectiveRadius * 0.90) * inverseThickness * 1.02;
        const float interiorRatio = angularDistance / max(effectiveRadius, 1.0e-4);
        const float cavity = 0.075 * exp(-interiorRatio * interiorRatio) *
                             (1.0 - smoothstep(effectiveRadius * 0.90, effectiveRadius * 1.12, angularDistance));
        radiance += (float3(1.04, 0.33, 0.48) * (exp(-outerDelta * outerDelta) * outerFilament) +
                     float3(0.28, 0.86, 0.96) * (exp(-innerDelta * innerDelta) * innerFilament + cavity)) *
                    remnantIntensity;
    }

    return radiance;
}
