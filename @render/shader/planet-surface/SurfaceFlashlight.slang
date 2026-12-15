#pragma once

// Handheld matte-diffuse flashlight irradiance (Off / Pocket / Searchlight / Flood),
// warm 5100 K LED tint with strictly Lambertian response (zero specular glare).
float3 evaluateSurfaceFlashlightIrradiance(
    float3 surfaceOffsetFromEyeMeters,
    float3 surfaceNormal,
    float4 flashlightOriginOffsetAndRangeMeters,
    float4 flashlightDirectionAndPower,
    float4 flashlightConeAndReferenceDistance
) {
    const float power = flashlightDirectionAndPower.w;
    if (power <= 0.001) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 offsetFromLight = surfaceOffsetFromEyeMeters - flashlightOriginOffsetAndRangeMeters.xyz;
    const float distanceMeters = length(offsetFromLight);
    const float rangeMeters = flashlightOriginOffsetAndRangeMeters.w;
    if (distanceMeters <= 0.01 || distanceMeters >= rangeMeters) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 lightToSurfaceDirection = offsetFromLight / distanceMeters;
    const float cosineAngle = dot(lightToSurfaceDirection, flashlightDirectionAndPower.xyz);
    const float spotFactor = smoothstep(
        flashlightConeAndReferenceDistance.y,
        flashlightConeAndReferenceDistance.x,
        cosineAngle
    );
    const float rangeFade = 1.0 - smoothstep(rangeMeters * 0.72, rangeMeters, distanceMeters);
    const float normalAlignment = max(dot(surfaceNormal, -lightToSurfaceDirection), 0.0);
    const float normalizedDistance = distanceMeters / max(flashlightConeAndReferenceDistance.z, 1.0);
    const float distanceAttenuation = 1.0 / (1.0 + normalizedDistance * normalizedDistance);
    const float3 warmLightEmittingDiodeTint = float3(1.0, 0.96, 0.88);
    return warmLightEmittingDiodeTint * (power * spotFactor * rangeFade * normalAlignment * distanceAttenuation);
}
