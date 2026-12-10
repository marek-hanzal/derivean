#pragma once

#include "space-sky/SolarPhotosphere.slang"

// Thomson scattering from a finite, limb-darkened photosphere (Minnaert 1930,
// van de Hulst 1950). See the coronal radiometry references in docs/credits.md.
float evaluateCoronalScatteringWeight(float inverseRadius, float squaredLineOfSightCosine, float limbDarkening) {
    const float sineSquared = inverseRadius * inverseRadius;
    const float cosineSquared = 1.0 - sineSquared;
    const float cosine = sqrt(cosineSquared);
    const float angularSpan = sineSquared / (1.0 + cosine);
    const float weightedLogarithm = cosineSquared * (0.5 * log((1.0 + inverseRadius) /
        (1.0 - inverseRadius))) / inverseRadius;
    const float weightedSolidAngle = (1.0 - limbDarkening) * angularSpan +
        limbDarkening * (1.0 - weightedLogarithm) * 0.5;
    const float weightedRadialMoment = (1.0 - limbDarkening) * angularSpan * (1.0 + cosine + cosineSquared) / 3.0 +
        limbDarkening * (2.0 - cosineSquared - cosineSquared * weightedLogarithm) * 0.125;
    const float weightedTangentialMoment = (weightedSolidAngle - weightedRadialMoment) * 0.5;
    // Azimuthally integrate the unpolarized (1 + cos²(scattering angle)) phase function.
    return weightedSolidAngle + lerp(weightedTangentialMoment, weightedRadialMoment, squaredLineOfSightCosine);
}

float evaluateCoronalDensity(float inverseRadius, float sineAbsoluteLatitude, SolarOpticsLayout optics) {
    float density = 0.0;
    for (uint termIndex = 0u; termIndex < 3u; ++termIndex) {
        const float4 term = optics.electronDensityTerms[termIndex];
        density += term.x * pow(inverseRadius, term.y) * (1.0 - term.z * pow(sineAbsoluteLatitude, term.w));
    }
    return density;
}

float integrateCoronalRay(float3 direction, float3 directionToSun, float sineSolarRadius, SolarOpticsLayout optics) {
    const float3 closestDisplacement = cross(direction, cross(direction, directionToSun)) / sineSolarRadius;
    const float impactSquared = dot(closestDisplacement, closestDisplacement);
    const float outerRadius = optics.maximumCoronaRadiusAndSolarRadiusMeters.x;
    const float innerRadius = optics.coronaNorthAndMinimumRadius.w;
    if (impactSquared >= outerRadius * outerRadius) return 0.0;

    const float outerDistance = sqrt(outerRadius * outerRadius - impactSquared);
    const float innerDistance = sqrt(max(0.0, innerRadius * innerRadius - impactSquared));
    const float pathLength = outerDistance - innerDistance;
    const float closestNorth = dot(closestDisplacement, optics.coronaNorthAndMinimumRadius.xyz);
    const float rayNorth = dot(direction, optics.coronaNorthAndMinimumRadius.xyz);
    const bool photosphereBlocksFarSide = impactSquared < 1.0;
    const uint samplesPerHalf = 24u;
    float column = 0.0;
    for (uint sampleIndex = 0u; sampleIndex < samplesPerHalf; ++sampleIndex) {
        // Resolve the steep density falloff near the inner shell and limb.
        const float nearFraction = float(sampleIndex) / float(samplesPerHalf);
        const float farFraction = float(sampleIndex + 1u) / float(samplesPerHalf);
        const float nearWeight = nearFraction * nearFraction;
        const float farWeight = farFraction * farFraction;
        const float sampleDistance = innerDistance + pathLength * (0.5 * (nearWeight + farWeight));
        const float inverseRadius = rsqrt(impactSquared + sampleDistance * sampleDistance);
        const float offsetNorth = sampleDistance * rayNorth;
        float density = evaluateCoronalDensity(inverseRadius, saturate(abs(closestNorth - offsetNorth) * inverseRadius), optics);
        if (!photosphereBlocksFarSide) {
            density += evaluateCoronalDensity(inverseRadius, saturate(abs(closestNorth + offsetNorth) * inverseRadius), optics);
        }
        const float lineOfSightCosine = sampleDistance * inverseRadius;
        column += (farWeight - nearWeight) * density * evaluateCoronalScatteringWeight(inverseRadius, lineOfSightCosine * lineOfSightCosine,
            optics.photosphereCenterRadianceAndLimbDarkening.w);
    }
    const float pathLengthMeters = pathLength * optics.maximumCoronaRadiusAndSolarRadiusMeters.y;
    // CODATA total Thomson cross section in m². Azimuth integration retains 3/8.
    const float thomsonCrossSectionSquareMeters = 6.6524587051e-29;
    return column * pathLengthMeters * (0.375 * thomsonCrossSectionSquareMeters);
}

float3 evaluateSolarCorona(float3 ray, float3 rightRayStep, float3 downRayStep, float pixelAngle,
    float lunarCoverage, SpaceSkyLayout layout) {
    const SolarOpticsLayout optics = layout.solarOptics;
    const float outerRadius = optics.maximumCoronaRadiusAndSolarRadiusMeters.x;
    const float solarSineRadius = layout.solarDiscAndEclipseModes.x;
    const float3 direction = normalize(ray);
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    if (outerRadius <= 0.0 || solarSineRadius <= 0.0 || lunarCoverage >= 1.0 ||
        layout.sunDirectionAndIrradianceScale.w <= 0.0 || dot(direction, sunDirection) <= 0.0 ||
        length(cross(direction, sunDirection)) > outerRadius * solarSineRadius + 0.5 * pixelAngle) return float3(0.0);

    float scatteredFraction = 0.0;
    // At gameplay FOV the limb gradient and lunar edge span multiple subpixel rays.
    if (pixelAngle > 0.10 * solarSineRadius) {
        const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
        const float lunarSineRadius = sin(layout.moonDirectionAndAngularRadius.w);
        for (uint sampleIndex = 0u; sampleIndex < 4u; ++sampleIndex) {
            const float horizontalOffset = (sampleIndex & 1u) == 0u ? -0.25 : 0.25;
            const float verticalOffset = sampleIndex < 2u ? -0.25 : 0.25;
            const float3 sampleRay = normalize(ray + rightRayStep * horizontalOffset + downRayStep * verticalOffset);
            if (lunarCoverage <= 0.0 || !rayHitsApparentSphere(sampleRay, moonDirection, lunarSineRadius)) {
                scatteredFraction += 0.25 * integrateCoronalRay(sampleRay, sunDirection, solarSineRadius, optics);
            }
        }
    } else {
        scatteredFraction = (1.0 - lunarCoverage) * integrateCoronalRay(direction, sunDirection, solarSineRadius, optics);
    }
    return optics.photosphereCenterRadianceAndLimbDarkening.xyz * scatteredFraction;
}
