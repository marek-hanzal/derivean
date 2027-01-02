// Shared planetary sky ray geometry and linear-HDR / AgX SDR display resolve used by both atmospheric and vacuum
// planet-surface sky fragment entry points.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/PlanetaryRayGeometry.slang"

struct PlanetSurfaceSkyRayContext {
    float3 observerPositionMeters;
    float planetRadiusMeters;
    float requestedOccluderRadiusMeters;
    float3 viewDirectionUnit;
    float3 observerUpDirection;
    bool occludedBySolidPlanet;
    float sunHeightAboveHorizonRadians;
};

PlanetSurfaceSkyRayContext buildPlanetSurfaceSkyRayContext(
    PlanetSurfaceSkyUniforms skyUniforms, float3 worldRay
) {
    PlanetSurfaceSkyRayContext context;
    context.observerPositionMeters = skyUniforms.observerPositionMeters.xyz;
    context.planetRadiusMeters = skyUniforms.atmosphericShellParameters.z;
    context.viewDirectionUnit = normalize(worldRay);
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(context.observerPositionMeters, context.viewDirectionUnit);
    context.observerUpDirection = rayFrame.observerRadiusMeters > 0.0
        ? (context.observerPositionMeters / rayFrame.observerRadiusMeters)
        : float3(0.0, 0.0, 0.0);
    context.requestedOccluderRadiusMeters =
        skyUniforms.observerPositionMeters.w > 0.0 ? skyUniforms.observerPositionMeters.w : context.planetRadiusMeters;
    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(context.requestedOccluderRadiusMeters, rayFrame.observerRadiusMeters);
    context.occludedBySolidPlanet = (rayFrame.observerProjectionMeters < 0.0) &&
        (rayFrame.impactDistanceSquared < effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters);
    context.sunHeightAboveHorizonRadians = evaluateSunHeightAbovePlanetLimbRadians(
        context.observerPositionMeters,
        context.planetRadiusMeters,
        skyUniforms.layout.sunDirectionAndIrradianceScale.xyz
    );
    return context;
}

half4 resolvePlanetSurfaceSkyDisplayOutput(
    float3 radiance, PlanetSurfaceSkyUniforms skyUniforms, float2 clipPositionPixels
) {
    if (skyUniforms.atmosphericShellParameters.w > 0.5) {
        return half4(clampLinearRadianceToSafeHalf3(radiance * skyUniforms.worldLookAndExposure.w), half(1.0h));
    }
    return half4(
        half3(encodeLinearToDitheredSrgb(applyAgxToneMapping(radiance, skyUniforms.worldLookAndExposure.w),
                                         clipPositionPixels)),
        half(1.0h));
}
