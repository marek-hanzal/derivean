#pragma once

#include "space-sky/SpaceSkyLayout.slang"

bool rayHitsApparentSphere(float3 ray, float3 directionToCenter, float sineAngularRadius) {
    const float3 transverse = cross(ray, directionToCenter);
    return dot(ray, directionToCenter) > 0.0 && dot(transverse, transverse) <= sineAngularRadius * sineAngularRadius;
}

float3 evaluateSolarPhotosphere(float3 ray, float3 rightRayStep, float3 downRayStep, float pixelAngle,
    float lunarCoverage, SpaceSkyLayout layout) {
    const float solarSineRadius = layout.solarDiscAndEclipseModes.x;
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    if (layout.solarDiscAndEclipseModes.y > 0.5 || lunarCoverage >= 1.0 ||
        layout.sunDirectionAndIrradianceScale.w <= 0.0) return float3(0.0);
    const float3 direction = normalize(ray);
    if (dot(direction, sunDirection) <= 0.0) return float3(0.0);
    const float solarOffset = length(cross(direction, sunDirection));
    const float halfPixelAngle = 0.5 * pixelAngle;
    const float solarCoverage = 1.0 - smoothstep(solarSineRadius - halfPixelAngle,
        solarSineRadius + halfPixelAngle, solarOffset);
    if (solarCoverage <= 0.0) return float3(0.0);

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
                const float3 sampleRay = normalize(ray + offset.x * rightRayStep + offset.y * downRayStep);
                if (rayHitsApparentSphere(sampleRay, sunDirection, solarSineRadius) &&
                    !rayHitsApparentSphere(sampleRay, moonDirection, lunarSineRadius)) ++visibleSamples;
            }
        }
        visibleCoverage = float(visibleSamples) / float(samplesPerAxis * samplesPerAxis);
    }

    // The projected miss distance gives the normal cosine at the near sphere intersection.
    const float impactParameter = solarOffset / solarSineRadius;
    const float normalCosine = sqrt(saturate(1.0 - impactParameter * impactParameter));
    const float4 centerRadianceAndLimbDarkening = layout.solarOptics.photosphereCenterRadianceAndLimbDarkening;
    const float limbDarkening = 1.0 - centerRadianceAndLimbDarkening.w * (1.0 - normalCosine);
    return centerRadianceAndLimbDarkening.xyz * (visibleCoverage * limbDarkening);
}
