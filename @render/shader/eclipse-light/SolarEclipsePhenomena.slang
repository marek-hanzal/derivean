#pragma once

#include "space-sky/SolarGlare.slang"

// Loop-free O(1) selenographic lunar limb relief profile (LOLA Smith et al. 2010: +/- 4..8 km crater valleys on the
// 1,737.4 km Moon, ~+/- 0.46% of lunar angular radius) using pure dot-product harmonics in the Moon's fixed frame.
float evaluateSelenographicLimbReliefFraction(float3 worldLimbDirectionUnit, SpaceSkyLayout layout) {
    const float3 lunarNorth = layout.moonNorthDirectionAndFill.xyz;
    const float3 lunarPrimeMeridian = layout.moonPrimeMeridianDirectionAndDistanceMeters.xyz;
    const float3 lunarEast = cross(lunarNorth, lunarPrimeMeridian);
    const float meridianComponent = dot(worldLimbDirectionUnit, lunarPrimeMeridian);
    const float eastComponent = dot(worldLimbDirectionUnit, lunarEast);
    const float northComponent = dot(worldLimbDirectionUnit, lunarNorth);
    const float basinProfile =
        0.34 * sin(northComponent * 11.0 + meridianComponent * 7.0 + eastComponent * 5.0 + 0.65) +
        0.26 * cos(northComponent * 19.0 - meridianComponent * 13.0 + eastComponent * 11.0 + 1.90) +
        0.22 * sin(northComponent * 31.0 + meridianComponent * 23.0 - eastComponent * 17.0 - 0.85) +
        0.18 * cos(northComponent * 47.0 - meridianComponent * 37.0 + eastComponent * 29.0 + 2.40);
    return clamp(basinProfile * 0.0046, -0.0046, 0.0046);
}

// Loop-free O(1) Baily's Beads and 2nd/3rd-contact Diamond Ring starburst (Baily 1838; Smith et al. 2010;
// Pasachoff 2009; docs/credits.md). Evaluates selenographic lunar limb valleys continuously at each pixel's own
// limb azimuth plus a compact jewel-like aureole and razor-thin 6-ray diffraction starburst at the contact point.
// Strictly zero in deep centered totality, concentric annular rings with no limb contact, full daytime Sun, and wide
// partial eclipses (> 12% visible disc).
float3 evaluateBailyBeadsAndDiamondRing(
    float3 viewDirectionUnit, float pixelAngleRadians, float displaySolarRadiusRadians,
    float foregroundOccluderCoverage, SpaceSkyLayout layout, DisplayedSolarVisibility visibility
) {
    const float irradianceScale = layout.sunDirectionAndIrradianceScale.w;
    const float displayLunarRadiusRadians = layout.moonDirectionAndAngularRadius.w;
    if (irradianceScale <= 0.0 || displaySolarRadiusRadians <= 0.0 || displayLunarRadiusRadians <= 0.0 ||
        visibility.horizonVisibleFraction <= 0.0 || visibility.lunarVisibleFraction >= 0.12) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
    const float3 sunCrossMoon = cross(sunDirection, moonDirection);
    const float sineCenterSeparation = length(sunCrossMoon);
    const float centerSeparationRadians = atan2(sineCenterSeparation, dot(sunDirection, moonDirection));
    const float innerContactRadiusDifference = displayLunarRadiusRadians - displaySolarRadiusRadians;
    const float rimClearanceRadians = centerSeparationRadians - innerContactRadiusDifference;
    // Deep centered totality keeps the smooth lunar limb well beyond all topographic valleys (zero totality bleed).
    if (innerContactRadiusDifference > 0.0 && rimClearanceRadians <= -0.0062 * displayLunarRadiusRadians) {
        return float3(0.0, 0.0, 0.0);
    }

    // Inside a concentric annular "Ring of Fire" (Moon strictly inside Sun with no limb contact), suppress single-point
    // Diamond Ring asymmetry and avoid any 180-degree direction flip as the Moon crosses exact solar center.
    const float annularInnerClearanceRadians =
        max(0.0, (displaySolarRadiusRadians - displayLunarRadiusRadians) - centerSeparationRadians);
    const float annularContactGate =
        1.0 - smoothstep(0.001 * displaySolarRadiusRadians, 0.012 * displaySolarRadiusRadians,
                         annularInnerClearanceRadians);
    if (annularContactGate <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 offsetFromMoon = sunDirection - moonDirection * dot(sunDirection, moonDirection);
    const float offsetLength = length(offsetFromMoon);
    if (offsetLength <= 1.0e-6) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 tangentTowardExposedRim = offsetFromMoon / offsetLength;
    const float3 exposedRimDirection = normalize(
        sunDirection * cos(displaySolarRadiusRadians) + tangentTowardExposedRim * sin(displaySolarRadiusRadians)
    );

    const float diamondAngleRadians = atan2(
        length(cross(viewDirectionUnit, exposedRimDirection)), dot(viewDirectionUnit, exposedRimDirection)
    );
    const float diamondHaloCutoffRadians = min(0.11, 5.5 * displaySolarRadiusRadians);
    if (diamondAngleRadians >= diamondHaloCutoffRadians) {
        return float3(0.0, 0.0, 0.0);
    }

    // 1. Continuous pixel-azimuth Baily's Beads along the solar limb where selenographic lunar valleys open up.
    float bailyBeadRadiance = 0.0;
    const float contactArcWeight = (1.0 - smoothstep(0.018, 0.060, visibility.lunarVisibleFraction)) *
        annularContactGate;
    if (contactArcWeight > 0.001) {
        const float3 solarTransverse = viewDirectionUnit - sunDirection * dot(viewDirectionUnit, sunDirection);
        const float solarOffsetRadians = length(solarTransverse);
        const float beadRadialWidthRadians = max(0.032 * displaySolarRadiusRadians, 1.05 * pixelAngleRadians);
        const float radialDistanceFromSolarLimb = abs(solarOffsetRadians - displaySolarRadiusRadians);
        if (solarOffsetRadians > 1.0e-6 && radialDistanceFromSolarLimb < 3.5 * beadRadialWidthRadians) {
            const float3 limbRadialUnit = solarTransverse / solarOffsetRadians;
            const float3 solarLimbDirection = normalize(
                sunDirection * cos(displaySolarRadiusRadians) + limbRadialUnit * sin(displaySolarRadiusRadians)
            );
            const float3 moonToLimbTangent =
                solarLimbDirection - moonDirection * dot(solarLimbDirection, moonDirection);
            const float moonToLimbLength = length(moonToLimbTangent);
            const float3 lunarLimbWorldUnit =
                moonToLimbLength > 1.0e-6 ? (moonToLimbTangent / moonToLimbLength) : limbRadialUnit;
            const float lunarLimbAngleRadians = atan2(moonToLimbLength, dot(solarLimbDirection, moonDirection));
            const float ruggedLunarRadiusRadians =
                displayLunarRadiusRadians * (1.0 + evaluateSelenographicLimbReliefFraction(lunarLimbWorldUnit, layout));
            const float exposedValleyHeightRadians = lunarLimbAngleRadians - ruggedLunarRadiusRadians;
            if (exposedValleyHeightRadians > 0.0) {
                const float valleyExposure =
                    saturate(exposedValleyHeightRadians / max(0.0034 * displayLunarRadiusRadians, 1.0e-6));
                const float radialRatio = radialDistanceFromSolarLimb / beadRadialWidthRadians;
                const float normalizedCutoff = saturate(1.0 - (radialRatio / 3.5) * (radialRatio / 3.5));
                const float beadSpot = exp(-radialRatio * radialRatio) * (normalizedCutoff * normalizedCutoff);
                bailyBeadRadiance = 10.5 * contactArcWeight * valleyExposure * beadSpot;
            }
        }
    }

    // 2. Compact jewel-like Diamond Ring aureole and needle-sharp 6-ray diffraction starburst at the contact point.
    const float normalizedHaloAngle = diamondAngleRadians / diamondHaloCutoffRadians;
    const float remainingHaloFraction = saturate(1.0 - normalizedHaloAngle * normalizedHaloAngle);
    const float haloWindow = remainingHaloFraction * remainingHaloFraction;

    const float smoothCrescentWindow = smoothstep(0.0002, 0.015, visibility.lunarVisibleFraction) *
        (1.0 - smoothstep(0.025, 0.12, visibility.lunarVisibleFraction));
    const float contactPeakWindow = contactArcWeight *
        smoothstep(-0.0055 * displayLunarRadiusRadians, 0.0025 * displayLunarRadiusRadians, rimClearanceRadians);
    const float diamondWindow = max(smoothCrescentWindow, 1.15 * contactPeakWindow) * annularContactGate;
    if (diamondWindow <= 1.0e-5 && bailyBeadRadiance <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }

    const float aureoleBase = 1.0 + diamondAngleRadians / (0.28 * displaySolarRadiusRadians);
    const float beadAureole = 1.0 / (aureoleBase * aureoleBase * aureoleBase);
    float diamondStarburst = 0.0;
    if (diamondAngleRadians > 1.0e-6 && diamondWindow > 1.0e-4) {
        const float3 rawSpikeAxisX = cross(sunDirection, tangentTowardExposedRim);
        const float spikeAxisLengthSquared = dot(rawSpikeAxisX, rawSpikeAxisX);
        if (spikeAxisLengthSquared > 1.0e-12) {
            const float3 spikeAxisX = rawSpikeAxisX * rsqrt(spikeAxisLengthSquared);
            const float3 spikeAxisY = cross(exposedRimDirection, spikeAxisX);
            const float3 tangentToPixel =
                viewDirectionUnit - exposedRimDirection * dot(viewDirectionUnit, exposedRimDirection);
            const float spikeAzimuthRadians = atan2(dot(tangentToPixel, spikeAxisY), dot(tangentToPixel, spikeAxisX));
            const float primaryCosine = cos(3.0 * spikeAzimuthRadians + 0.22);
            const float primaryPower2 = primaryCosine * primaryCosine;
            const float primaryPower4 = primaryPower2 * primaryPower2;
            const float primaryPower8 = primaryPower4 * primaryPower4;
            const float primaryPower16 = primaryPower8 * primaryPower8;
            const float primaryPower32 = primaryPower16 * primaryPower16;
            const float primaryRays = primaryPower32 * primaryPower32 * primaryPower32;
            const float secondaryCosine = cos(6.0 * spikeAzimuthRadians - 0.55);
            const float secondaryPower2 = secondaryCosine * secondaryCosine;
            const float secondaryPower4 = secondaryPower2 * secondaryPower2;
            const float secondaryPower8 = secondaryPower4 * secondaryPower4;
            const float secondaryPower16 = secondaryPower8 * secondaryPower8;
            const float secondaryPower32 = secondaryPower16 * secondaryPower16;
            const float secondaryRays = secondaryPower32 * secondaryPower32;
            const float radialRayDecay = exp(-diamondAngleRadians / (1.35 * displaySolarRadiusRadians)) /
                (1.0 + diamondAngleRadians / (0.35 * displaySolarRadiusRadians));
            diamondStarburst = (1.85 * primaryRays + 0.45 * secondaryRays) * radialRayDecay;
        }
    }

    const float3 solarChromaticity = extractSolarChromaticity(layout.solarOptics);
    const float3 diamondTint = solarChromaticity * float3(1.12, 0.99, 0.84);
    const float clampedOccluderCoverage = saturate(foregroundOccluderCoverage);
    const float beadTransmission = lerp(1.0, 0.02, clampedOccluderCoverage);
    const float starburstTransmission = lerp(1.0, 0.025, clampedOccluderCoverage);
    const float totalDiamondGlow = (6.8 * beadAureole + diamondStarburst) * diamondWindow * haloWindow;
    return diamondTint * (irradianceScale * visibility.horizonVisibleFraction *
        (bailyBeadRadiance * beadTransmission + totalDiamondGlow * starburstTransmission));
}

// Thin H-alpha / He D3 rose-crimson solar chromosphere arc at 2nd/3rd contact and Carrington-locked prominence
// arches (40,000-95,000 km = 0.06-0.14 R_sun) peeking around the dark lunar limb during totality (Pasachoff 2009;
// docs/credits.md).
float3 evaluateSolarChromosphereAndProminences(
    float3 viewDirectionUnit, float pixelAngleRadians, float displaySolarRadiusRadians,
    float lunarCoverage, float lunarVisibleFraction, SpaceSkyLayout layout
) {
    const float irradianceScale = layout.sunDirectionAndIrradianceScale.w;
    if (irradianceScale <= 0.0 || displaySolarRadiusRadians <= 0.0 || lunarCoverage >= 1.0 ||
        lunarVisibleFraction >= 0.08) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    if (dot(viewDirectionUnit, sunDirection) <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 transverseOffset = viewDirectionUnit - sunDirection * dot(viewDirectionUnit, sunDirection);
    const float solarOffsetRadians = length(transverseOffset);
    const float normalizedRadius = solarOffsetRadians / displaySolarRadiusRadians;
    if (normalizedRadius < 0.985 || normalizedRadius > 1.18 + (pixelAngleRadians / displaySolarRadiusRadians)) {
        return float3(0.0, 0.0, 0.0);
    }

    const float unoccludedLunarTransmission = 1.0 - saturate(lunarCoverage);
    const float heightAbovePhotosphere = max(0.0, normalizedRadius - 1.0);
    const float limbInnerGate = smoothstep(0.988, 1.001, normalizedRadius);
    const float chromosphereProfile = limbInnerGate * exp(-heightAbovePhotosphere / 0.014);

    float prominenceSignal = 0.0;
    if (solarOffsetRadians > 1.0e-6 && heightAbovePhotosphere < 0.145) {
        const float3 limbWorldUnit = transverseOffset / solarOffsetRadians;
        const SolarOpticsLayout optics = layout.solarOptics;
        const float3 rawHeliographicLimb = float3(
            dot(limbWorldUnit, optics.coronaPrimeMeridianAndMaximumRadius.xyz),
            dot(limbWorldUnit, optics.coronaPositiveLongitudeAndSolarRadiusMeters.xyz),
            dot(limbWorldUnit, optics.coronaNorthAndMinimumRadius.xyz)
        );
        const float heliographicLengthSquared = dot(rawHeliographicLimb, rawHeliographicLimb);
        if (heliographicLengthSquared > 1.0e-6) {
            const float3 heliographicLimb = rawHeliographicLimb * rsqrt(heliographicLengthSquared);
            if (abs(heliographicLimb.x) + abs(heliographicLimb.y) > 1.0e-6) {
                const float latitudeDelta = (abs(heliographicLimb.z) - 0.34) / 0.25;
                const float activeLatitudeGate = exp(-latitudeDelta * latitudeDelta);
                const float longitudeRadians = atan2(heliographicLimb.y, heliographicLimb.x);
                const float primaryWave = saturate(0.5 + 0.5 * cos(longitudeRadians * 3.0 + 0.75));
                const float primaryWave2 = primaryWave * primaryWave;
                const float primaryWave4 = primaryWave2 * primaryWave2;
                const float primaryWave8 = primaryWave4 * primaryWave4;
                const float secondaryWave = saturate(0.5 + 0.5 * cos(longitudeRadians * 5.0 - 1.65));
                const float secondaryWave2 = secondaryWave * secondaryWave;
                const float secondaryWave4 = secondaryWave2 * secondaryWave2;
                const float secondaryWave8 = secondaryWave4 * secondaryWave4;
                const float archCluster = primaryWave8 * primaryWave8 +
                    0.85 * (secondaryWave8 * secondaryWave8 * secondaryWave4);
                const float prominenceHeightLimit = 0.055 + 0.080 * saturate(archCluster);
                const float prominenceRadialEnvelope =
                    limbInnerGate * (1.0 - smoothstep(0.030, prominenceHeightLimit, heightAbovePhotosphere));
                prominenceSignal = activeLatitudeGate * saturate(archCluster) * prominenceRadialEnvelope;
            }
        }
    }

    const float eclipseReveal = 1.0 - smoothstep(0.0, 0.065, lunarVisibleFraction);
    const float3 hydrogenAlphaRoseColor = float3(1.00, 0.11, 0.34);
    const float totalChromosphericIntensity = (3.20 * chromosphereProfile + 2.80 * prominenceSignal) *
        eclipseReveal * unoccludedLunarTransmission * irradianceScale;
    return hydrogenAlphaRoseColor * totalChromosphericIntensity;
}
