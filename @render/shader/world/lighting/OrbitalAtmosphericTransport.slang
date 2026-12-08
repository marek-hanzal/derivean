#pragma once

#include "world/SkyRadiance.slang"

// Compose surface radiance with foreground air before AgX (Bruneton 2017, aerial perspective, docs/credits.md).
float3 applyOrbitalAtmosphericTransport(
    float3 surfaceRadiance,
    float3 surfaceRadialDirection,
    float surfaceElevationMeters,
    SkyDomeUniforms skyUniforms
) {
    const float pressureScale = skyUniforms.atmosphericSunDirectionAndPressureScale.w;
    if (pressureScale <= 0.0) {
        return surfaceRadiance;
    }

    const float planetRadiusMeters = skyUniforms.atmosphereObserverPositionAndRadius.w;
    const float3 observerPositionMeters = skyUniforms.atmosphereObserverPositionAndRadius.xyz;
    const float3 surfacePositionMeters = surfaceRadialDirection * (planetRadiusMeters + surfaceElevationMeters);
    const float3 observerToSurfaceMeters = surfacePositionMeters - observerPositionMeters;
    const float distanceToSurfaceMeters = length(observerToSurfaceMeters);
    if (distanceToSurfaceMeters <= 0.0) {
        return surfaceRadiance;
    }

    float3 viewTransmittance;
    const float3 foregroundRadiance = evaluateAtmosphericShellRadiance(
        observerToSurfaceMeters / distanceToSurfaceMeters,
        skyUniforms.atmosphericSunDirectionAndPressureScale.xyz,
        skyUniforms.sunDirectionAndSolarScale.w,
        observerPositionMeters, planetRadiusMeters, skyUniforms.atmosphereAndExposure.x,
        pressureScale, kSolarAngularRadiusRadians, viewTransmittance, distanceToSurfaceMeters
    );
    return surfaceRadiance * viewTransmittance + foregroundRadiance;
}
