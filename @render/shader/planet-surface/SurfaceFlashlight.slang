#pragma once

struct SurfaceFlashlightLightSample {
    float3 directionToLightUnit;
    float3 incidentIrradianceRgb;
    float valid;
};

// Handheld flashlight beam sample (Off / Pocket / Searchlight / Flood), warm 5100 K light-emitting diode tint,
// returning incident irradiance divided by pi (matching DeRivean's linear diffuse radiance convention) before
// surface cosine weighting so solid matte and dielectric liquid water share one physical light source.
SurfaceFlashlightLightSample evaluateSurfaceFlashlightLightSample(
    float3 surfaceOffsetFromEyeMeters,
    float4 flashlightOriginOffsetAndRangeMeters,
    float4 flashlightDirectionAndPower,
    float4 flashlightConeAndReferenceDistance
) {
    SurfaceFlashlightLightSample sample;
    sample.directionToLightUnit = float3(0.0, 1.0, 0.0);
    sample.incidentIrradianceRgb = float3(0.0, 0.0, 0.0);
    sample.valid = 0.0;
    const float power = flashlightDirectionAndPower.w;
    if (power <= 0.001) {
        return sample;
    }
    const float3 offsetFromLight = surfaceOffsetFromEyeMeters - flashlightOriginOffsetAndRangeMeters.xyz;
    const float distanceMeters = length(offsetFromLight);
    const float rangeMeters = flashlightOriginOffsetAndRangeMeters.w;
    if (distanceMeters <= 0.01 || distanceMeters >= rangeMeters) {
        return sample;
    }
    const float3 lightToSurfaceDirection = offsetFromLight / distanceMeters;
    const float cosineAngle = dot(lightToSurfaceDirection, flashlightDirectionAndPower.xyz);
    const float spotFactor = smoothstep(
        flashlightConeAndReferenceDistance.y,
        flashlightConeAndReferenceDistance.x,
        cosineAngle
    );
    const float rangeFade = 1.0 - smoothstep(rangeMeters * 0.72, rangeMeters, distanceMeters);
    const float normalizedDistance = distanceMeters / max(flashlightConeAndReferenceDistance.z, 1.0);
    const float distanceAttenuation = 1.0 / (1.0 + normalizedDistance * normalizedDistance);
    const float3 warmLightEmittingDiodeTint = float3(1.0, 0.96, 0.88);
    sample.directionToLightUnit = -lightToSurfaceDirection;
    sample.incidentIrradianceRgb = warmLightEmittingDiodeTint * (power * spotFactor * rangeFade * distanceAttenuation);
    sample.valid = (spotFactor * rangeFade > 0.0) ? 1.0 : 0.0;
    return sample;
}

// Handheld matte-diffuse flashlight irradiance (Off / Pocket / Searchlight / Flood),
// warm 5100 K light-emitting diode tint with strictly Lambertian response (zero specular glare).
float3 evaluateSurfaceFlashlightIrradiance(
    float3 surfaceOffsetFromEyeMeters,
    float3 surfaceNormal,
    float4 flashlightOriginOffsetAndRangeMeters,
    float4 flashlightDirectionAndPower,
    float4 flashlightConeAndReferenceDistance
) {
    const SurfaceFlashlightLightSample sample = evaluateSurfaceFlashlightLightSample(
        surfaceOffsetFromEyeMeters, flashlightOriginOffsetAndRangeMeters, flashlightDirectionAndPower,
        flashlightConeAndReferenceDistance
    );
    return sample.incidentIrradianceRgb * max(dot(surfaceNormal, sample.directionToLightUnit), 0.0);
}
