#pragma once

#include "space-sky/AnalyticalCoronalDensity.slang"
#include "space-sky/SolarPhotosphere.slang"

float3 toCoronalDensityFrame(float3 sunCenteredDisplacement, SolarOpticsLayout optics) {
    return float3(dot(sunCenteredDisplacement, optics.coronaPrimeMeridianAndMaximumRadius.xyz),
        dot(sunCenteredDisplacement, optics.coronaPositiveLongitudeAndSolarRadiusMeters.xyz),
        dot(sunCenteredDisplacement, optics.coronaNorthAndMinimumRadius.xyz));
}

// Thomson scattering from a finite, limb-darkened photosphere (Minnaert 1930,
// van de Hulst 1950). See the coronal radiometry references in docs/credits.md.
float evaluateCoronalScatteringWeight(float inverseRadius, float squaredLineOfSightCosine, float limbDarkening) {
    const float clampedInverseRadius = clamp(inverseRadius, 1.0e-5, 1.0 - 1.0e-5);
    const float sineSquared = clampedInverseRadius * clampedInverseRadius;
    const float cosineSquared = max(1.0e-10, 1.0 - sineSquared);
    const float cosine = sqrt(cosineSquared);
    const float angularSpan = sineSquared / (1.0 + cosine);
    const float weightedLogarithm = cosineSquared * (0.5 * log((1.0 + clampedInverseRadius) /
        (1.0 - clampedInverseRadius))) / clampedInverseRadius;
    const float weightedSolidAngle = (1.0 - limbDarkening) * angularSpan +
        limbDarkening * (1.0 - weightedLogarithm) * 0.5;
    const float weightedRadialMoment = (1.0 - limbDarkening) * angularSpan * (1.0 + cosine + cosineSquared) / 3.0 +
        limbDarkening * (2.0 - cosineSquared - cosineSquared * weightedLogarithm) * 0.125;
    const float weightedTangentialMoment = (weightedSolidAngle - weightedRadialMoment) * 0.5;
    // Azimuthally integrate the unpolarized (1 + cos²(scattering angle)) phase function.
    return weightedSolidAngle + lerp(weightedTangentialMoment, weightedRadialMoment, squaredLineOfSightCosine);
}

float integrateCoronalRay(float3 direction, float3 directionToSun, float sineSolarRadius, SolarOpticsLayout optics) {
    if (sineSolarRadius <= 1.0e-7) return 0.0;
    const float3 closestDisplacement = cross(direction, cross(direction, directionToSun)) / sineSolarRadius;
    const float impactSquared = dot(closestDisplacement, closestDisplacement);
    const float outerRadius = optics.coronaPrimeMeridianAndMaximumRadius.w;
    const float innerRadius = optics.coronaNorthAndMinimumRadius.w;
    if (outerRadius <= 0.0 || impactSquared >= outerRadius * outerRadius) return 0.0;

    const float outerDistance = sqrt(max(0.0, outerRadius * outerRadius - impactSquared));
    const float innerDistance = sqrt(max(0.0, innerRadius * innerRadius - impactSquared));
    const float pathLength = max(0.0, outerDistance - innerDistance);
    if (pathLength <= 1.0e-7) return 0.0;
    const float3 closestHeliographic = toCoronalDensityFrame(closestDisplacement, optics);
    const float3 rayHeliographic = toCoronalDensityFrame(direction, optics);
    const bool photosphereBlocksFarSide = impactSquared < 1.0;
    // Match analytical quadrature density to the radial density gradient: steep inner r^-16 + r^-6 limb & polar plumes
    // (< 1.9 solar radii) use 22 samples/half; smooth outer r^-2.14 streamer stalks (>= 1.9) converge cleanly at 12.
    const uint samplesPerHalf = impactSquared < 3.61 ? 22u : 12u;
    float column = 0.0;
    for (uint sampleIndex = 0u; sampleIndex < samplesPerHalf; ++sampleIndex) {
        // Resolve the steep density falloff near the inner shell and limb.
        const float nearFraction = float(sampleIndex) / float(samplesPerHalf);
        const float farFraction = float(sampleIndex + 1u) / float(samplesPerHalf);
        const float nearWeight = nearFraction * nearFraction;
        const float farWeight = farFraction * farFraction;
        const float sampleDistance = innerDistance + pathLength * (0.5 * (nearWeight + farWeight));
        const float inverseRadius =
            min(rsqrt(max(impactSquared + sampleDistance * sampleDistance, 1.0e-6)), 1.0 - 1.0e-5);
        const float3 pathOffset = sampleDistance * rayHeliographic;
        const AnalyticalCoronalRadialState radial =
            evaluateAnalyticalCoronalRadialState(inverseRadius, outerRadius);
        float density = evaluateAnalyticalPhysicalCoronalDensity(closestHeliographic - pathOffset, radial);
        if (!photosphereBlocksFarSide) {
            density += evaluateAnalyticalPhysicalCoronalDensity(closestHeliographic + pathOffset, radial);
        }
        const float lineOfSightCosine = sampleDistance * inverseRadius;
        column += (farWeight - nearWeight) * density * evaluateCoronalScatteringWeight(inverseRadius, lineOfSightCosine * lineOfSightCosine,
            optics.photosphereCenterRadianceAndLimbDarkening.w);
    }
    const float pathLengthMeters = pathLength * optics.coronaPositiveLongitudeAndSolarRadiusMeters.w;
    // CODATA total Thomson cross section in m². Azimuth integration retains 3/8.
    const float thomsonCrossSectionSquareMeters = 6.6524587051e-29;
    return column * pathLengthMeters * (0.375 * thomsonCrossSectionSquareMeters);
}

float3 evaluateSolarCorona(float3 ray, float3 rightRayStep, float3 downRayStep, float pixelAngle,
    float lunarCoverage, float lunarVisibleFraction, SpaceSkyLayout layout) {
    const SolarOpticsLayout optics = layout.solarOptics;
    const float outerRadius = optics.coronaPrimeMeridianAndMaximumRadius.w;
    const float solarSineRadius = layout.solarDiscAndEclipseModes.x;
    const float rayLengthSquared = dot(ray, ray);
    if (rayLengthSquared <= 1.0e-12) return float3(0.0);
    const float3 direction = ray * rsqrt(rayLengthSquared);
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    if (outerRadius <= 0.0 || solarSineRadius <= 0.0 || lunarCoverage >= 1.0 ||
        layout.sunDirectionAndIrradianceScale.w <= 0.0 || dot(direction, sunDirection) <= 0.0 ||
        length(cross(direction, sunDirection)) > outerRadius * solarSineRadius + 0.5 * pixelAngle) return float3(0.0);

    float scatteredFraction = 0.0;
    const float unoccludedLunarTransmission = 1.0 - saturate(lunarCoverage);
    // At gameplay FOV the limb gradient and lunar edge span multiple subpixel rays.
    // Average only unoccluded subpixel rays so inner corona hidden behind the Moon never leaks across the edge,
    // and strictly multiply by (1.0 - lunarCoverage) so distant corona never bleeds over the foreground Moon.
    if (pixelAngle > 0.10 * solarSineRadius) {
        const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
        const float lunarSineRadius = sin(layout.moonDirectionAndAngularRadius.w);
        float unoccludedSampleSum = 0.0;
        float unoccludedSampleCount = 0.0;
        for (uint sampleIndex = 0u; sampleIndex < 4u; ++sampleIndex) {
            const float horizontalOffset = (sampleIndex & 1u) == 0u ? -0.25 : 0.25;
            const float verticalOffset = sampleIndex < 2u ? -0.25 : 0.25;
            const float3 rawSampleRay = ray + rightRayStep * horizontalOffset + downRayStep * verticalOffset;
            const float sampleRayLengthSquared = dot(rawSampleRay, rawSampleRay);
            const float3 sampleRay =
                sampleRayLengthSquared > 1.0e-12 ? (rawSampleRay * rsqrt(sampleRayLengthSquared)) : direction;
            if (lunarCoverage <= 0.0 || !rayHitsApparentSphere(sampleRay, moonDirection, lunarSineRadius)) {
                unoccludedSampleSum += integrateCoronalRay(sampleRay, sunDirection, solarSineRadius, optics);
                unoccludedSampleCount += 1.0;
            }
        }
        if (unoccludedSampleCount > 0.0) {
            scatteredFraction = unoccludedLunarTransmission * (unoccludedSampleSum / unoccludedSampleCount);
        }
    } else {
        scatteredFraction = unoccludedLunarTransmission * integrateCoronalRay(direction, sunDirection, solarSineRadius, optics);
    }
    // Reveal the faint Thomson-scattered analytical K-corona streamers naturally as eclipse totality darkens the glare.
    const float eclipseAdaptationGain = lerp(90.0, 1.0, smoothstep(0.0, 0.14, lunarVisibleFraction));
    return optics.photosphereCenterRadianceAndLimbDarkening.xyz * (scatteredFraction * eclipseAdaptationGain);
}
