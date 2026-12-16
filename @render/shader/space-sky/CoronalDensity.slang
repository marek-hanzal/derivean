#pragma once

#include "space-sky/SpaceSkyLayout.slang"

[[vk::binding(2, 2)]] Sampler3D coronalElectronDensityTexture : register(t2, space2) : register(s2, space2);

float3 toCoronalDensityFrame(float3 sunCenteredDisplacement, SolarOpticsLayout optics) {
    return float3(dot(sunCenteredDisplacement, optics.coronaPrimeAndVolumeEnabled.xyz),
        dot(sunCenteredDisplacement, optics.coronaPositiveLongitudeAndDensityScale.xyz),
        dot(sunCenteredDisplacement, optics.coronaNorthAndMinimumRadius.xyz));
}

float sampleCoronalElectronDensity(float3 heliographicPosition, float inverseRadius, SolarOpticsLayout optics) {
    const float sineLatitude = clamp(heliographicPosition.z * inverseRadius, -1.0, 1.0);
    if (optics.coronaPrimeAndVolumeEnabled.w > 0.5) {
        // PSI's fixed Carrington snapshot. The three filters operate on log2 density;
        // longitude repeats and the radius and colatitude dimensions clamp.
        static const float densityPi = 3.141592653589793;
        const float3 volumeSize = optics.densityVolumeSizeAndInverseLogRadialRange.xyz;
        const float radialFraction = log((rcp(inverseRadius) - 1.0) / (optics.coronaNorthAndMinimumRadius.w - 1.0)) *
            optics.densityVolumeSizeAndInverseLogRadialRange.w;
        const float colatitudeFraction = acos(sineLatitude) / densityPi;
        const float longitudeRadians = abs(heliographicPosition.x) + abs(heliographicPosition.y) > 0.0 ?
            atan2(heliographicPosition.y, heliographicPosition.x) : 0.0;
        const float3 indices = float3(radialFraction * (volumeSize.x - 1.0), colatitudeFraction * (volumeSize.y - 1.0),
            longitudeRadians * volumeSize.z / (2.0 * densityPi));
        const float logarithmicDensity = coronalElectronDensityTexture.SampleLevel((indices + 0.5) / volumeSize, 0.0).r;
        return optics.coronaPositiveLongitudeAndDensityScale.w * exp2(logarithmicDensity);
    }

    float density = 0.0;
    for (uint termIndex = 0u; termIndex < 3u; ++termIndex) {
        const float4 term = optics.electronDensityTerms[termIndex];
        density += term.x * pow(inverseRadius, term.y) * (1.0 - term.z * pow(abs(sineLatitude), term.w));
    }
    return density;
}
