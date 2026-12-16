#pragma once

#include "space-sky/ComputedMilkyWay.slang"
#include "space-sky/DeepSkyObjects.slang"
#include "space-sky/SolarAngularRadius.slang"
#include "space-sky/SolarCorona.slang"
#include "space-sky/SolarGlare.slang"
#include "space-sky/SolarSystemPlanets.slang"
#include "space-sky/ZodiacalLightAndComet.slang"
#include "world/SiderealStarfield.slang"

[[vk::binding(0, 2)]] Sampler2D moonTexture : register(t0, space2) : register(s0, space2);

static const float skyPi = 3.14159265359;

float3 decodeSrgbToLinear(float3 encodedColor) {
    return select(encodedColor <= 0.04045, encodedColor / 12.92, pow((encodedColor + 0.055) / 1.055, 2.4));
}

float3 projectSkyDirectionToGalactic(float3 direction, SpaceSkyLayout layout) {
    return float3(dot(direction, layout.galacticAxisCenter.xyz),
        dot(direction, layout.galacticAxisEast.xyz), dot(direction, layout.galacticAxisNorth.xyz));
}

float computeDiscCoverage(float chordDistance, float discRadius, float pixelAngle) {
    const float halfPixelAngle = 0.5 * pixelAngle;
    return 1.0 - smoothstep(discRadius - halfPixelAngle, discRadius + halfPixelAngle, chordDistance);
}

float3 drawPreviewSun(float3 direction, float3 directionToSun, float pixelAngle) {
    const float chordDistance = length(direction - directionToSun);
    const float normalizedRadius = chordDistance / kSolarAngularRadiusRadians;
    if (normalizedRadius > 5.0) {
        return float3(0.0);
    }
    const float3 sunlight = float3(1.0, 0.86, 0.67);
    const float discCoverage = computeDiscCoverage(chordDistance, kSolarAngularRadiusRadians, pixelAngle);
    const float limbDarkening = 0.50 + 0.50 * sqrt(saturate(1.0 - normalizedRadius * normalizedRadius));
    const float halo = 0.23 * exp(-2.2 * max(0.0, normalizedRadius - 1.0)) * (1.0 - smoothstep(3.0, 5.0, normalizedRadius));
    return sunlight * (18.0 * discCoverage * limbDarkening + halo);
}

struct MoonDiscSample {
    float3 radiance;
    float coverage;
    float nearDistanceMeters;
};

MoonDiscSample evaluateMoonDisc(float3 direction, float pixelAngle, SpaceSkyLayout layout) {
    MoonDiscSample sample = {};
    const float angularRadius = layout.moonDirectionAndAngularRadius.w;
    const float3 directionToMoon = layout.moonDirectionAndAngularRadius.xyz;
    const float facing = dot(direction, directionToMoon);
    if (angularRadius <= 0.0 || facing <= 0.0) return sample;
    const float sineRadius = sin(angularRadius);
    const float3 projectedOffset = cross(direction, directionToMoon);
    const float squaredOffset = dot(projectedOffset, projectedOffset);
    sample.coverage = computeDiscCoverage(sqrt(squaredOffset), sineRadius, pixelAngle);
    if (sample.coverage <= 0.0) return sample;

    // Solve the ray against a sphere at unit center distance. Antialiased samples
    // just outside the disk extend the tangent surface point to the pixel edge.
    const float nearDistanceRatio = facing - sqrt(max(0.0, sineRadius * sineRadius - squaredOffset));
    const float3 surfaceNormal = normalize(direction * nearDistanceRatio - directionToMoon);
    const float3 north = layout.moonNorthDirectionAndFill.xyz;
    const float3 primeMeridian = layout.moonPrimeMeridianDirectionAndDistanceMeters.xyz;
    const float3 east = cross(north, primeMeridian);
    const float2 textureCoordinate = float2(
        0.5 + atan2(dot(surfaceNormal, east), dot(surfaceNormal, primeMeridian)) / (2.0 * skyPi),
        0.5 - asin(clamp(dot(surfaceNormal, north), -1.0, 1.0)) / skyPi);
    const float3 reflectance = decodeSrgbToLinear(moonTexture.SampleLevel(textureCoordinate, 0.0).rgb);
    float directSunlight = 1.0;
    if (layout.solarDiscAndEclipseModes.z > 0.5) {
        const EclipseGeometry geometry = layout.eclipseGeometry;
        const float3 point = geometry.moonCenterAndRadius.xyz + surfaceNormal * geometry.moonCenterAndRadius.w;
        directSunlight = evaluateVisibleSolarDiscFraction(geometry.sunCenterAndRadius.xyz - point,
            geometry.sunCenterAndRadius.w, -point, 1.0);
    }
    const float incidence = saturate(dot(surfaceNormal, layout.moonSunwardDirectionAndIrradianceScale.xyz));
    sample.radiance = reflectance * (layout.moonNorthDirectionAndFill.w +
        1.1 * layout.moonSunwardDirectionAndIrradianceScale.w * incidence * directSunlight);
    sample.nearDistanceMeters = nearDistanceRatio * layout.moonPrimeMeridianDirectionAndDistanceMeters.w;
    return sample;
}

float3 compositeSpaceSky(float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep,
    float pixelAngle, MoonDiscSample moon, SpaceSkyLayout layout, float sunHeightAboveHorizonRadians = skyPi,
    float3 horizonUpDirection = float3(0.0)) {
    const float3 direction = normalize(unnormalizedRay);
    const float3 galacticDirection = projectSkyDirectionToGalactic(direction, layout);
    const MilkyWaySample milkyWay = evaluateComputedMilkyWay(galacticDirection);
    float3 background = float3(0.0014, 0.0018, 0.0026) + milkyWay.radiance;
    background += evaluateDeepSkyObjects(galacticDirection, pixelAngle);
    background += 0.68 * evaluateSiderealStarfield(
        projectSkyDirectionToGalactic(unnormalizedRay, layout),
        projectSkyDirectionToGalactic(rightRayStep, layout),
        projectSkyDirectionToGalactic(downRayStep, layout),
        milkyWay.galacticStarDensityWeight,
        milkyWay.dustTransmittance);
    background += evaluateZodiacalLight(direction, layout.sunDirectionAndIrradianceScale.xyz, layout.solarSystem);
    background += evaluatePeriodicGreatComet(direction, pixelAngle, layout.solarSystem);
    background += evaluateSolarSystemPlanets(direction, pixelAngle, layout.solarSystem);

    const DisplayedSolarVisibility visibility =
        evaluateDisplayedSolarVisibility(layout, sunHeightAboveHorizonRadians, horizonUpDirection);
    float3 photosphereRadiance = float3(0.0);
    float3 glareRadiance = float3(0.0);
    if (layout.solarDiscAndEclipseModes.x > 0.0) {
        const SolarPhotosphereSample photosphere = evaluateSolarPhotosphere(
            unnormalizedRay, rightRayStep, downRayStep, pixelAngle, moon.coverage, layout);
        photosphereRadiance = photosphere.radiance;
        glareRadiance = evaluateSolarOpticalGlare(direction, moon.coverage, layout, visibility);
    } else {
        photosphereRadiance = (1.0 - moon.coverage) * layout.sunDirectionAndIrradianceScale.w *
            drawPreviewSun(direction, layout.sunDirectionAndIrradianceScale.xyz, pixelAngle);
    }
    const float3 corona = evaluateSolarCorona(
        unnormalizedRay, rightRayStep, downRayStep, pixelAngle, moon.coverage, visibility.lunarVisibleFraction, layout);
    return lerp(background, moon.radiance, moon.coverage) + photosphereRadiance + glareRadiance + corona;
}

float3 evaluateSpaceSky(float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep, SpaceSkyLayout layout,
    float sunHeightAboveHorizonRadians = skyPi, float3 horizonUpDirection = float3(0.0)) {
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(unnormalizedRay);
    const MoonDiscSample moon = evaluateMoonDisc(normalize(unnormalizedRay), pixelAngle, layout);
    return compositeSpaceSky(unnormalizedRay, rightRayStep, downRayStep, pixelAngle, moon, layout,
        sunHeightAboveHorizonRadians, horizonUpDirection);
}
