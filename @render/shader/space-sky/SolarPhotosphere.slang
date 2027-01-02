#pragma once

#include "space-sky/SpaceSkyLayout.slang"

struct SolarPhotosphereSample {
    float3 radiance;
    float visibleCoverage;
};

bool rayHitsApparentSphere(float3 ray, float3 directionToCenter, float sineAngularRadius) {
    const float3 transverse = cross(ray, directionToCenter);
    return dot(ray, directionToCenter) > 0.0 && dot(transverse, transverse) <= sineAngularRadius * sineAngularRadius;
}

float3 extractSolarChromaticity(SolarOpticsLayout optics) {
    const float3 centerRadiance = optics.photosphereCenterRadianceAndLimbDarkening.xyz;
    const float centerLuminance = dot(centerRadiance, float3(0.2126, 0.7152, 0.0722));
    if (centerLuminance <= 1.0e-6) {
        return float3(1.04, 1.00, 0.92);
    }
    return centerRadiance / centerLuminance;
}

// Quadratic wavelength-dependent Eddington / Neckel-Labs solar limb darkening (see docs/credits.md).
// Shifts smoothly from a dazzling white-hot core (>10 linear HDR under AgX) to a fiery golden-amber limb.
SolarPhotosphereSample evaluateSolarPhotosphere(float3 ray, float3 rightRayStep, float3 downRayStep, float pixelAngle,
    float lunarCoverage, SpaceSkyLayout layout) {
    SolarPhotosphereSample result = {};
    const float solarSineRadius = layout.solarDiscAndEclipseModes.x;
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    const float irradianceScale = layout.sunDirectionAndIrradianceScale.w;
    if (solarSineRadius <= 0.0 || irradianceScale <= 0.0) {
        return result;
    }
    const float rayLengthSquared = dot(ray, ray);
    if (rayLengthSquared <= 1.0e-12) {
        return result;
    }
    const float3 direction = ray * rsqrt(rayLengthSquared);
    if (dot(direction, sunDirection) <= 0.0) {
        return result;
    }
    const float solarOffset = length(cross(direction, sunDirection));
    const float halfPixelAngle = 0.5 * pixelAngle;
    const float solarCoverage = 1.0 - smoothstep(solarSineRadius - halfPixelAngle,
        solarSineRadius + halfPixelAngle, solarOffset);
    if (layout.solarDiscAndEclipseModes.y > 0.5 || lunarCoverage >= 1.0 || solarCoverage <= 0.0) {
        return result;
    }

    float visibleCoverage = solarCoverage * (1.0 - lunarCoverage);
    if (solarCoverage < 1.0 && lunarCoverage > 0.0) {
        // Classify both spheres at the same positions when both limbs cross one pixel.
        // Independent filtered coverages would let sunlight leak through at contact.
        const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
        const float lunarSineRadius = sin(layout.moonDirectionAndAngularRadius.w);
        const int samplesPerAxis = 4;
        uint visibleSamples = 0u;
        for (int row = 0; row < samplesPerAxis; ++row) {
            for (int column = 0; column < samplesPerAxis; ++column) {
                const float2 offset = (float2(column, row) + 0.5) / float(samplesPerAxis) - 0.5;
                const float3 rawSampleRay = ray + offset.x * rightRayStep + offset.y * downRayStep;
                const float sampleRayLengthSquared = dot(rawSampleRay, rawSampleRay);
                const float3 sampleRay =
                    sampleRayLengthSquared > 1.0e-12 ? (rawSampleRay * rsqrt(sampleRayLengthSquared)) : direction;
                if (rayHitsApparentSphere(sampleRay, sunDirection, solarSineRadius) &&
                    !rayHitsApparentSphere(sampleRay, moonDirection, lunarSineRadius)) {
                    ++visibleSamples;
                }
            }
        }
        visibleCoverage = float(visibleSamples) / float(samplesPerAxis * samplesPerAxis);
    }
    result.visibleCoverage = visibleCoverage;
    if (visibleCoverage <= 0.0) {
        return result;
    }

    // Projected miss distance gives emergence cosine mu = sqrt(1 - r^2) across the displayed solar disc.
    const float impactParameter = saturate(solarOffset / solarSineRadius);
    const float normalCosine = sqrt(saturate(1.0 - impactParameter * impactParameter));
    const float oneMinusCosine = 1.0 - normalCosine;
    const float3 linearLimbCoefficients = float3(0.50, 0.64, 0.79);
    const float3 quadraticLimbCoefficients = float3(0.35, 0.30, 0.19);
    const float3 spectralLimbDarkening = max(float3(0.02, 0.01, 0.005),
        1.0 - linearLimbCoefficients * oneMinusCosine -
        quadraticLimbCoefficients * (oneMinusCosine * oneMinusCosine));
    const float3 solarChromaticity = extractSolarChromaticity(layout.solarOptics);
    const float displayCorePeakRadiance = 14.5 * irradianceScale;
    result.radiance = solarChromaticity * spectralLimbDarkening * (displayCorePeakRadiance * visibleCoverage);
    return result;
}
