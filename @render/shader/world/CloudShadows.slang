// Analytic parallax cloud-deck shadow attenuation shared across the orbital globe and chart-space surface shaders.
#pragma once

#include "world/CloudMacroFieldCommon.slang"

// Parallax surface cloud shadow factor [0.30, 1.0] for the 3D orbital globe and planet surface (strictly 1.0 when
// clouds are absent or when surfaceAltitudeMeters lies above the cloud deck top).
float evaluateOrbitalGlobeCloudShadow(
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters, AtmosphericOpticalUniforms optics,
    float surfaceAltitudeMeters = 0.0
) {
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    if (cloudCoverage <= 1.0e-4) {
        return 1.0;
    }
    const float sunCosine = dot(surfaceNormalUnit, sunDirectionUnit);
    if (sunCosine <= 0.0) {
        return 1.0;
    }
    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudTopAltitudeMeters = cloudBaseAltitudeMeters + cloudThicknessMeters;
    const float aboveBaseWeight =
        saturate((cloudTopAltitudeMeters - surfaceAltitudeMeters) / max(cloudThicknessMeters, 1.0));
    if (aboveBaseWeight <= 1.0e-4) {
        return 1.0;
    }
    const float cloudMidpointAltitudeMeters = cloudBaseAltitudeMeters + 0.5 * cloudThicknessMeters;
    const float heightToCloudMidpointMeters = max(0.0, cloudMidpointAltitudeMeters - surfaceAltitudeMeters);
    const float shadowDistanceMeters =
        min(heightToCloudMidpointMeters / max(sunCosine, 0.15), 8.0 * heightToCloudMidpointMeters);
    const float surfaceRadiusMeters = max(planetRadiusMeters + surfaceAltitudeMeters, 1.0);
    const float3 cloudHitDirection =
        normalize(surfaceNormalUnit * surfaceRadiusMeters + sunDirectionUnit * shadowDistanceMeters);
    const float macroField = sampleCloudMacroField(applyCloudCoriolisShear(cloudHitDirection));
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
    const float shadowDensity =
        saturate((macroField - threshold) / max(1.0 - threshold, 0.12)) * smoothstep(0.0, 0.05, cloudCoverage) *
        aboveBaseWeight;
    return lerp(1.0, 0.30, shadowDensity * smoothstep(0.0, 0.20, sunCosine));
}

// Evaluates analytic planetary cloud-deck shadow attenuation for chart-space surface and dynamic-voxel fragments,
// transforming chart axes to planetary world directions so shadows match sky volumetric clouds and orbital globe views.
float evaluateSurfaceChartCloudShadow(
    float3 chartRadialUpUnit, float3 chartSunDirectionUnit, float3 chartEastWorld, float3 chartUpWorld,
    float3 chartSouthWorld, float planetRadiusMeters, float surfaceAltitudeMeters,
    AtmosphericOpticalUniforms optics
) {
    if (optics.cloudDeckAltitudeCoverageAndExtinction.z <= 1.0e-4) {
        return 1.0;
    }
    const float3 worldSurfaceNormalRaw =
        chartEastWorld * chartRadialUpUnit.x +
        chartUpWorld * chartRadialUpUnit.y +
        chartSouthWorld * chartRadialUpUnit.z;
    const float3 worldSunDirectionRaw =
        chartEastWorld * chartSunDirectionUnit.x +
        chartUpWorld * chartSunDirectionUnit.y +
        chartSouthWorld * chartSunDirectionUnit.z;
    const float3 worldSurfaceNormal =
        dot(worldSurfaceNormalRaw, worldSurfaceNormalRaw) > 1.0e-6 ? normalize(worldSurfaceNormalRaw) : chartRadialUpUnit;
    const float3 worldSunDirection =
        dot(worldSunDirectionRaw, worldSunDirectionRaw) > 1.0e-6 ? normalize(worldSunDirectionRaw) : chartSunDirectionUnit;
    return evaluateOrbitalGlobeCloudShadow(
        worldSurfaceNormal, worldSunDirection, planetRadiusMeters, optics, surfaceAltitudeMeters
    );
}
