#pragma once

#include "space-sky/SolarAngularRadius.slang"
#include "space-sky/SpaceSkyLayout.slang"
#include "world/SiderealStarfield.slang"

[[vk::binding(0, 2)]] Sampler2D milkyWayTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D moonTexture : register(t1, space2) : register(s1, space2);

static const float skyPi = 3.14159265359;

float3 decodeSkyTextureColor(float3 encodedColor) {
    return select(encodedColor <= 0.04045, encodedColor / 12.92, pow((encodedColor + 0.055) / 1.055, 2.4));
}

float3 projectSkyDirectionToGalactic(float3 direction, SpaceSkyLayout layout) {
    return float3(dot(direction, layout.galacticAxisCenter.xyz),
        dot(direction, layout.galacticAxisEast.xyz), dot(direction, layout.galacticAxisNorth.xyz));
}

float3 sampleMilkyWay(float3 galacticDirection) {
    const float longitudeRadians = atan2(galacticDirection.y, galacticDirection.x);
    const float latitudeRadians = asin(clamp(galacticDirection.z, -1.0, 1.0));
    // The original NASA panorama is galactic, with longitude increasing to the left.
    const float2 textureCoordinate = float2(0.5 - longitudeRadians / (2.0 * skyPi), 0.5 - latitudeRadians / skyPi);
    return 0.30 * decodeSkyTextureColor(milkyWayTexture.SampleLevel(textureCoordinate, 0.0).rgb);
}

float computeDiscCoverage(float chordDistance, float discRadius, float pixelAngle) {
    const float halfPixelAngle = 0.5 * pixelAngle;
    return 1.0 - smoothstep(discRadius - halfPixelAngle, discRadius + halfPixelAngle, chordDistance);
}

float3 drawSunDisc(float3 direction, float3 directionToSun, float pixelAngle) {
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

float3 drawMoonDisc(
    float3 background, float3 direction, float3 directionToMoon, float3 moonlightDirection, float angularRadius, float pixelAngle
) {
    const float chordDistance = length(direction - directionToMoon);
    const float coverage = computeDiscCoverage(chordDistance, angularRadius, pixelAngle);
    if (coverage == 0.0) {
        return background;
    }
    const float3 celestialUp = abs(directionToMoon.y) < 0.99 ? float3(0.0, 1.0, 0.0) : float3(0.0, 0.0, 1.0);
    const float3 discRight = normalize(cross(directionToMoon, celestialUp));
    const float3 discUp = cross(discRight, directionToMoon);
    const float2 discCoordinate = float2(dot(direction, discRight), dot(direction, discUp)) / angularRadius;
    const float towardObserver = sqrt(saturate(1.0 - dot(discCoordinate, discCoordinate)));
    const float3 surfaceNormal = normalize(discRight * discCoordinate.x + discUp * discCoordinate.y -
        directionToMoon * towardObserver);
    const float2 textureCoordinate = float2(0.5 + atan2(discCoordinate.x, towardObserver) / (2.0 * skyPi),
        0.5 - asin(clamp(discCoordinate.y, -1.0, 1.0)) / skyPi);
    const float3 reflectance = decodeSkyTextureColor(moonTexture.SampleLevel(textureCoordinate, 0.0).rgb);
    const float illumination = 0.015 + 1.1 * saturate(dot(surfaceNormal, moonlightDirection));
    return lerp(background, reflectance * illumination, coverage);
}

float3 evaluateSpaceSky(
    float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep, SpaceSkyLayout layout
) {
    const float3 direction = normalize(unnormalizedRay);
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(unnormalizedRay);
    float3 background = float3(0.0016, 0.0020, 0.0028) + sampleMilkyWay(projectSkyDirectionToGalactic(direction, layout));
    background += 0.55 * evaluateSiderealStarfield(projectSkyDirectionToGalactic(unnormalizedRay, layout),
        projectSkyDirectionToGalactic(rightRayStep, layout), projectSkyDirectionToGalactic(downRayStep, layout));
    background += layout.sunDirectionAndIrradianceScale.w *
        drawSunDisc(direction, layout.sunDirectionAndIrradianceScale.xyz, pixelAngle);
    if (layout.moonDirectionAndAngularRadius.w > 0.0) {
        background = drawMoonDisc(background, direction, layout.moonDirectionAndAngularRadius.xyz,
            layout.sunDirectionAndIrradianceScale.xyz, layout.moonDirectionAndAngularRadius.w, pixelAngle);
    }
    return background;
}
