#pragma once

#include "eclipse-light/LunarEclipseUmbra.slang"
#include "eclipse-light/SolarEclipsePhenomena.slang"
#include "space-sky/ConstellationBrightStars.slang"
#include "space-sky/DeepSkyObjects.slang"
#include "space-sky/SolarAngularRadius.slang"
#include "space-sky/SolarCorona.slang"
#include "space-sky/SolarGlare.slang"
#include "space-sky/SolarSystemPlanets.slang"
#include "space-sky/ZodiacalLightAndComet.slang"
#include "world/SiderealStarfield.slang"

[[vk::binding(0, 2)]] Sampler2D computedMilkyWayTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D moonTexture : register(t1, space2) : register(s1, space2);

static const float skyPi = 3.14159265359;

struct BakedMilkyWaySample {
    float3 radiance;
    float dustTransmittance;
    float galacticStarDensityWeight;
};

float3 decodeSrgbToLinear(float3 encodedColor) {
    const float3 clampedColor = saturate(encodedColor);
    return select(
        clampedColor <= 0.04045, clampedColor / 12.92,
        pow(max((clampedColor + 0.055) / 1.055, float3(1.0e-6, 1.0e-6, 1.0e-6)), float3(2.4, 2.4, 2.4)));
}

float3 projectSkyDirectionToGalactic(float3 direction, SpaceSkyLayout layout) {
    return float3(dot(direction, layout.galacticAxisCenter.xyz),
        dot(direction, layout.galacticAxisEast.xyz), dot(direction, layout.galacticAxisNorth.xyz));
}

BakedMilkyWaySample sampleComputedMilkyWay(float3 unitDirection) {
    BakedMilkyWaySample sample = {};
    const float longitudeRadians = atan2(unitDirection.y, unitDirection.x);
    const float latitudeRadians = asin(clamp(unitDirection.z, -1.0, 1.0));
    const float2 textureCoordinate = float2(
        0.5 + longitudeRadians / (2.0 * skyPi),
        0.5 - latitudeRadians / skyPi);
    const float4 bakedSample = computedMilkyWayTexture.SampleLevel(textureCoordinate, 0.0);
    sample.radiance = (bakedSample.rgb * bakedSample.rgb) * 2.0;
    sample.dustTransmittance = saturate(bakedSample.a);
    const float latitudeRatio = max(abs(unitDirection.z), 1.0e-5) * 4.545455;
    sample.galacticStarDensityWeight = saturate(
        exp(-latitudeRatio * sqrt(latitudeRatio)) * (0.45 + 0.55 * saturate(0.5 + 0.5 * unitDirection.x)));
    return sample;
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
    float3 lunarEclipseUmbralIrradiance = float3(0.0, 0.0, 0.0);
    if (layout.solarDiscAndEclipseModes.z > 0.5) {
        const EclipseGeometry geometry = layout.eclipseGeometry;
        const float3 point = geometry.moonCenterAndRadius.xyz + surfaceNormal * geometry.moonCenterAndRadius.w;
        const LunarSurfaceEclipseIllumination lunarEclipse = evaluateLunarSurfaceEclipseIllumination(point, layout);
        directSunlight = lunarEclipse.directSunlightFraction;
        lunarEclipseUmbralIrradiance = lunarEclipse.umbralIrradiance;
    }
    const float incidence = saturate(dot(surfaceNormal, layout.moonSunwardDirectionAndIrradianceScale.xyz));
    const float directTerm = incidence * directSunlight;
    const float3 moonCenterInPlanetRadii = layout.eclipseGeometry.moonCenterAndRadius.xyz;
    const float moonCenterDistanceSquared = dot(moonCenterInPlanetRadii, moonCenterInPlanetRadii);
    float earthshineIncidence = 0.0;
    if (moonCenterDistanceSquared > 1.0e-6) {
        const float inverseMoonCenterDistance = rsqrt(moonCenterDistanceSquared);
        const float3 directionFromMoonToEarth = -moonCenterInPlanetRadii * inverseMoonCenterDistance;
        const float earthAngularSine = saturate(inverseMoonCenterDistance);
        const float cosineToEarth = dot(surfaceNormal, directionFromMoonToEarth);
        const float horizonVisibility = smoothstep(-earthAngularSine, earthAngularSine, cosineToEarth);
        const float grazingWeight = 0.5 * earthAngularSine * horizonVisibility * horizonVisibility;
        earthshineIncidence = max(cosineToEarth, 0.0) * horizonVisibility +
            grazingWeight * (1.0 - smoothstep(0.0, earthAngularSine, cosineToEarth));
    } else {
        earthshineIncidence = saturate(dot(surfaceNormal, -directionToMoon));
    }
    const float3 earthshineRadiance =
        layout.moonEarthshineColorAndStrength.rgb * layout.moonEarthshineColorAndStrength.w *
        earthshineIncidence * saturate(1.0 - 0.85 * directTerm);
    const float3 solarIllumination =
        (float3(1.1 * directTerm) + lunarEclipseUmbralIrradiance * incidence) *
        layout.moonSunwardDirectionAndIrradianceScale.w;
    sample.radiance = reflectance * (earthshineRadiance + solarIllumination);
    sample.nearDistanceMeters = nearDistanceRatio * layout.moonPrimeMeridianDirectionAndDistanceMeters.w;
    return sample;
}

float3 evaluateSolarDiscAndCorona(float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep,
    float3 direction, float pixelAngle, float moonCoverage, SpaceSkyLayout layout,
    float sunHeightAboveHorizonRadians, float3 horizonUpDirection) {
    float3 photosphereRadiance = float3(0.0);
    float3 glareRadiance = float3(0.0);
    float3 corona = float3(0.0);
    const float solarIrradianceScale = layout.sunDirectionAndIrradianceScale.w;
    if (solarIrradianceScale > 0.0) {
        const float sunAlignment = dot(direction, layout.sunDirectionAndIrradianceScale.xyz);
        if (sunAlignment > 0.0) {
            const float solarSineRadius = layout.solarDiscAndEclipseModes.x;
            const float maximumCoronaRadius = layout.solarOptics.coronaPrimeMeridianAndMaximumRadius.w;
            const float maximumSolarAngleRadians =
                max(0.25, maximumCoronaRadius * max(solarSineRadius, kSolarAngularRadiusRadians) + 0.04 + 0.5 * pixelAngle);
            if (sunAlignment > cos(min(maximumSolarAngleRadians, 1.55))) {
                const DisplayedSolarVisibility visibility =
                    evaluateDisplayedSolarVisibility(layout, sunHeightAboveHorizonRadians, horizonUpDirection);
                if (solarSineRadius > 0.0) {
                    const float displaySolarRadiusRadians = asin(clamp(solarSineRadius, 0.0, 1.0));
                    const SolarPhotosphereSample photosphere = evaluateSolarPhotosphere(
                        unnormalizedRay, rightRayStep, downRayStep, pixelAngle, moonCoverage, layout);
                    photosphereRadiance = photosphere.radiance;
                    glareRadiance = evaluateSolarOpticalGlare(direction, moonCoverage, layout, visibility);
                    if (visibility.lunarVisibleFraction < 0.12) {
                        glareRadiance += evaluateBailyBeadsAndDiamondRing(
                            direction, pixelAngle, displaySolarRadiusRadians, moonCoverage, layout, visibility);
                    }
                    if (visibility.lunarVisibleFraction < 0.08) {
                        corona += evaluateSolarChromosphereAndProminences(
                            direction, pixelAngle, displaySolarRadiusRadians, moonCoverage,
                            visibility.lunarVisibleFraction, layout);
                    }
                } else {
                    photosphereRadiance = (1.0 - moonCoverage) * solarIrradianceScale *
                        drawPreviewSun(direction, layout.sunDirectionAndIrradianceScale.xyz, pixelAngle);
                }
                if (visibility.lunarVisibleFraction < 0.999) {
                    corona += evaluateSolarCorona(unnormalizedRay, rightRayStep, downRayStep, pixelAngle, moonCoverage,
                        visibility.lunarVisibleFraction, layout);
                }
            }
        }
    }
    return photosphereRadiance + glareRadiance + corona;
}

float3 compositeSpaceSky(float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep,
    float pixelAngle, MoonDiscSample moon, SpaceSkyLayout layout, float sunHeightAboveHorizonRadians = skyPi,
    float3 horizonUpDirection = float3(0.0), float starVisibility = 1.0) {
    const float3 direction = normalize(unnormalizedRay);
    const float clampedStarVisibility = saturate(starVisibility);
    float3 background = float3(0.0, 0.0, 0.0);
    if (clampedStarVisibility > 0.0) {
        const float3 galacticDirection = projectSkyDirectionToGalactic(direction, layout);
        const float galacticLengthSquared = dot(galacticDirection, galacticDirection);
        const float3 unitGalacticDirection =
            galacticLengthSquared > 1.0e-6 ? (galacticDirection * rsqrt(galacticLengthSquared)) : float3(1.0, 0.0, 0.0);
        const BakedMilkyWaySample milkyWay = sampleComputedMilkyWay(unitGalacticDirection);
        background = float3(0.0014, 0.0018, 0.0026) + milkyWay.radiance;
        background += evaluateDeepSkyObjects(unitGalacticDirection, pixelAngle);
        const ConstellationBrightStarSample constellationStars =
            evaluateConstellationBrightStars(unitGalacticDirection, pixelAngle);
        background += constellationStars.radiance;
        background += 0.68 * (1.0 - constellationStars.proceduralSuppression) * evaluateSiderealStarfield(
            projectSkyDirectionToGalactic(unnormalizedRay, layout),
            projectSkyDirectionToGalactic(rightRayStep, layout),
            projectSkyDirectionToGalactic(downRayStep, layout),
            milkyWay.galacticStarDensityWeight,
            milkyWay.dustTransmittance);
        if (layout.solarSystem.supernovaGalacticDirectionAndIntensity.w > 0.0) {
            background += evaluateGalacticSupernova(unitGalacticDirection, pixelAngle, layout.solarSystem);
        }
        background += evaluateZodiacalLight(direction, layout.sunDirectionAndIrradianceScale.xyz, layout.solarSystem);
        if (layout.solarSystem.cometDustTailAxisAndIntensity.w > 0.0) {
            background += evaluatePeriodicGreatComet(direction, pixelAngle, layout.solarSystem);
        }
        background += evaluateSolarSystemPlanets(direction, pixelAngle, layout.solarSystem);
        background *= clampedStarVisibility;
    }

    return lerp(background, moon.radiance, moon.coverage) + evaluateSolarDiscAndCorona(
        unnormalizedRay, rightRayStep, downRayStep, direction, pixelAngle, moon.coverage, layout,
        sunHeightAboveHorizonRadians, horizonUpDirection);
}

// Fast bright-daytime path evaluating only Moon disc and Solar photosphere/glare/corona once atmospheric inscatter
// reaches full daylight luminance (skyInscatterLuminance >= 0.025, where starVisibility == 0.0 identically).
float3 evaluateDaytimeSunAndMoonSky(float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep,
    SpaceSkyLayout layout, float sunHeightAboveHorizonRadians = skyPi, float3 horizonUpDirection = float3(0.0)) {
    const float3 direction = normalize(unnormalizedRay);
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(unnormalizedRay);
    const MoonDiscSample moon = evaluateMoonDisc(direction, pixelAngle, layout);
    return moon.radiance * moon.coverage + evaluateSolarDiscAndCorona(
        unnormalizedRay, rightRayStep, downRayStep, direction, pixelAngle, moon.coverage, layout,
        sunHeightAboveHorizonRadians, horizonUpDirection);
}

float3 evaluateSpaceSky(float3 unnormalizedRay, float3 rightRayStep, float3 downRayStep, SpaceSkyLayout layout,
    float sunHeightAboveHorizonRadians = skyPi, float3 horizonUpDirection = float3(0.0), float starVisibility = 1.0) {
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(unnormalizedRay);
    const MoonDiscSample moon = evaluateMoonDisc(normalize(unnormalizedRay), pixelAngle, layout);
    return compositeSpaceSky(unnormalizedRay, rightRayStep, downRayStep, pixelAngle, moon, layout,
        sunHeightAboveHorizonRadians, horizonUpDirection, starVisibility);
}
