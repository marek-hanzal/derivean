#pragma once

#include "SkyAtmosphericShell.slang"
#include "SkyDomeUniforms.slang"

// IAU 2015 nominal solar radius R_sun = 6.957e8 m at 1 AU = 1.495978707e11 m -> angular radius 0.26645 deg (diameter 0.5329 deg).
static const float kSolarAngularRadiusRadians = 0.00465047;

float3 evaluateDirectionalSkyRadiance(
    float3 viewDirectionUnit,
    SkyDomeUniforms uniforms,
    out float solarDiscCoverage,
    out float3 skyDomeRadiance,
    out float3 starlightTransmittance,
    out float3 photosphereRadiance
) {
    const float3 sunDirectionUnit = normalize(uniforms.sunDirectionAndSolarScale.xyz);
    const float solarLuminosityScale = max(uniforms.sunDirectionAndSolarScale.w, 0.0);
    const bool enableSunDisc = uniforms.atmosphereAndExposure.w > 0.5;
    float3 solarTransmittance = float3(1.0, 1.0, 1.0);
    starlightTransmittance = float3(1.0, 1.0, 1.0);
    skyDomeRadiance = float3(0.0, 0.0, 0.0);
    const float surfacePressureScale = uniforms.atmosphericSunDirectionAndPressureScale.w;
    if (surfacePressureScale > 0.0) {
        const float3 observerPositionMeters = uniforms.atmosphereObserverPositionAndRadius.xyz;
        const float planetRadiusMeters = uniforms.atmosphereObserverPositionAndRadius.w;
        const float densityScaleHeightMeters = uniforms.atmosphereAndExposure.x;
        skyDomeRadiance = evaluateAtmosphericShellRadiance(
            viewDirectionUnit, uniforms.atmosphericSunDirectionAndPressureScale.xyz,
            solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
            densityScaleHeightMeters, surfacePressureScale, kSolarAngularRadiusRadians, starlightTransmittance
        );
        solarTransmittance = starlightTransmittance;
    }

    // Physical Sun disc with Eddington (1926) / Hestroffer & Magnan (1998) limb darkening & subtle inner corona.
    solarDiscCoverage = 0.0;
    photosphereRadiance = float3(0.0);
    float3 coronaRadiance = float3(0.0);
    if (enableSunDisc && solarLuminosityScale > 0.0) {
        const float angularDistanceRadians =
            2.0 * asin(min(1.0, 0.5 * length(viewDirectionUnit - sunDirectionUnit)));
        if (angularDistanceRadians < 0.14) {
            const float edgeFilterWidthRadians = max(fwidth(angularDistanceRadians), 1.0e-4);
            solarDiscCoverage = 1.0 - smoothstep(
                kSolarAngularRadiusRadians - edgeFilterWidthRadians * 0.6,
                kSolarAngularRadiusRadians + edgeFilterWidthRadians * 0.6,
                angularDistanceRadians
            );
            const float normalizedDiscRadius = min(angularDistanceRadians / kSolarAngularRadiusRadians, 1.0);
            const float cosineEmergenceAngle = sqrt(max(0.0, 1.0 - normalizedDiscRadius * normalizedDiscRadius));
            // Spectral broadband limb-darkening coefficients (Eddington u ~ 0.6; Cox 2000 / Hestroffer & Magnan 1998).
            const float3 limbDarkeningFactor =
                float3(1.0, 1.0, 1.0) - float3(0.50, 0.60, 0.72) * (1.0 - cosineEmergenceAngle);
            const float3 photosphereChromaticity = float3(1.00, 0.96, 0.90);
            const float3 coronaChromaticity = float3(1.00, 0.90, 0.72);

            const float exteriorRadialRatio = max(angularDistanceRadians / kSolarAngularRadiusRadians - 1.0, 0.0);
            const float innerCoronaGlow =
                0.68 * exp(-2.2 * exteriorRadialRatio) +
                0.085 / (1.0 + pow(exteriorRadialRatio * 1.15, 2.3));
            const float coronaAngularWindow = 1.0 - smoothstep(0.045, 0.13, angularDistanceRadians);

            const float3 incidentSolarRadiance = solarLuminosityScale * solarTransmittance;
            photosphereRadiance =
                photosphereChromaticity * limbDarkeningFactor * (solarDiscCoverage * 36.0) * incidentSolarRadiance;
            coronaRadiance =
                coronaChromaticity * (innerCoronaGlow * coronaAngularWindow * 1.85) * incidentSolarRadiance;
        }
    }

    return coronaRadiance + skyDomeRadiance;
}
