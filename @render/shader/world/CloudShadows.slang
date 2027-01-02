// Analytic Beer-Lambert parallax cloud-deck shadow attenuation and Eddington two-stream diffuse cloud transmission
// shared across the orbital globe and chart-space surface shaders (with zero artificial direct-sun overcast floor).
// References: Eddington (1916); Chandrasekhar (1960); Hillaire (2020) (docs/credits.md).
#pragma once

#include "world/CloudMacroFieldCommon.slang"

// Evaluates physical Beer-Lambert parallax surface cloud direct-sun transmittance in [0.0, 1.0] (strictly 1.0 when
// clouds are absent or when surfaceAltitudeMeters lies above the cloud deck top; approaches 0.0 under thick opaque
// overcast so hard direct-sun VSM shadows vanish cleanly and yield to soft Eddington diffuse overcast lighting).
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
    const float peakExtinctionPerMeter = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0);
    const float cloudTopAltitudeMeters = cloudBaseAltitudeMeters + cloudThicknessMeters;
    const float aboveBaseWeight =
        saturate((cloudTopAltitudeMeters - surfaceAltitudeMeters) / max(cloudThicknessMeters, 1.0));
    if (aboveBaseWeight <= 1.0e-4 || peakExtinctionPerMeter <= 1.0e-8) {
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
    if (shadowDensity <= 1.0e-4) {
        return 1.0;
    }
    // Physical slanted Beer-Lambert optical depth through the cloud deck: moderate under broken cumulus (allowing
    // vivid sunbreaks) and deep (tau >= 8 -> T_direct < 0.0004) under continuous opaque overcast.
    const float effectiveSlantThicknessMeters =
        min((cloudThicknessMeters * 0.52) / max(sunCosine, 0.18), 4.5 * cloudThicknessMeters);
    const float overcastOpticalBoost = lerp(0.75, 1.65, smoothstep(0.68, 0.98, cloudCoverage));
    const float slantOpticalDepth =
        shadowDensity * peakExtinctionPerMeter * effectiveSlantThicknessMeters * overcastOpticalBoost;
    const float beerTransmittance = exp(-slantOpticalDepth);
    return lerp(1.0, beerTransmittance, smoothstep(0.0, 0.16, sunCosine));
}

// Eddington two-stream diffuse solar transmission T_diff(tau) = 1 / (1 + 0.75 * (1 - g) * tau) through an overcast
// cloud deck, used to smoothly replace attenuated direct sunlight with soft cool overcast sky-dome illumination.
float evaluateCloudOvercastDiffuseTransmission(AtmosphericOpticalUniforms optics, float solarZenithCosine) {
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    if (cloudCoverage <= 1.0e-4 || solarZenithCosine <= -0.08) {
        return 0.0;
    }
    const float cloudThicknessMeters = max(optics.cloudDeckAltitudeCoverageAndExtinction.y, 0.0);
    const float peakExtinctionPerMeter = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0);
    const float asymmetry = clamp(optics.cloudAlbedoAndPhaseAsymmetry.w, 0.45, 0.85);
    const float meanVerticalOpticalDepth =
        peakExtinctionPerMeter * cloudThicknessMeters * (0.28 + 0.52 * cloudCoverage);
    const float eddingtonTransmission = 1.0 / (1.0 + 0.75 * (1.0 - asymmetry) * meanVerticalOpticalDepth);
    return cloudCoverage * eddingtonTransmission * smoothstep(-0.08, 0.24, solarZenithCosine);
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
