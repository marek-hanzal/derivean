#pragma once

#include "SkyAtmosphericShell.slang"
#include "SkyDomeUniforms.slang"

// Kasten & Young (1989), Rayleigh (1871), Henyey & Greenstein (1941), Nishita et al. (1993),
// Bruneton & Neyret (2008), and photosphere limb darkening from Eddington (1926) and
// Hestroffer & Magnan (1998). See the rendering credits for the sky and solar model.
static const float kDegreesPerRadian = 57.2957795130823208768;
static const float kRadiansPerDegree = 0.01745329251994329577;
// IAU 2015 nominal solar radius R_sun = 6.957e8 m at 1 AU = 1.495978707e11 m -> angular radius 0.26645 deg (diameter 0.5329 deg).
static const float kSolarAngularRadiusRadians = 0.00465047;

// Dimensionless Kasten & Young (1989) relative optical air mass for spherical atmospheric shells.
float evaluateKastenYoungAirMass(float elevationRadians) {
    const float clampedDegrees = max(-1.0, elevationRadians * kDegreesPerRadian);
    const float denominator =
        sin(max(0.0, clampedDegrees) * kRadiansPerDegree) +
        0.50572 * pow(clampedDegrees + 6.07995, -1.6364);
    return min(38.0, 1.0 / max(denominator, 1.0e-3));
}

// Optical-depth-gated Rayleigh + Mie + Chappuis ozone sky scattering (Rayleigh 1871; Henyey & Greenstein 1941;
// Nishita et al. 1993; Bruneton & Neyret 2008). Returns exact zero radiance and unit transmittance in vacuum.
float3 evaluateAtmosphericSkyRadiance(
    float3 viewDirectionUnit,
    float3 sunDirectionUnit,
    float atmosphericColumnScale,
    float solarLuminosityScale,
    out float3 solarTransmittanceOut,
    out float3 starlightTransmittanceOut
) {
    solarTransmittanceOut = float3(1.0, 1.0, 1.0);
    starlightTransmittanceOut = float3(1.0, 1.0, 1.0);
    if (atmosphericColumnScale <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }

    const float sunElevationSine = clamp(sunDirectionUnit.y, -1.0, 1.0);
    const float sunElevationRadians = asin(sunElevationSine);
    const float sunElevationDegrees = sunElevationRadians * kDegreesPerRadian;
    const float twilightWeight = (sunElevationDegrees >= 0.0) ? 1.0 : exp(sunElevationDegrees * 0.34);

    const float sunAirMass = evaluateKastenYoungAirMass(max(-0.012, sunElevationRadians));
    const float viewElevationSine = max(viewDirectionUnit.y, 0.015);
    const float viewAirMass = evaluateKastenYoungAirMass(asin(viewElevationSine));
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);

    // 1-bar reference vertical optical depths scaled strictly by authoritative atmospheric column density.
    const float3 rayleighOpticalDepth = referenceRayleighOpticalDepth * atmosphericColumnScale;
    const float3 mieOpticalDepth = referenceMieOpticalDepth * atmosphericColumnScale;
    const float3 ozoneOpticalDepth = referenceOzoneOpticalDepth * atmosphericColumnScale;

    const float lowSunFactor = exp(-max(0.0, sunElevationDegrees) / 9.0);
    const float3 solarColumnOpticalDepth =
        rayleighOpticalDepth +
        mieOpticalDepth * 0.95 +
        ozoneOpticalDepth * (1.0 + lowSunFactor * 2.1);
    solarTransmittanceOut = exp(-solarColumnOpticalDepth * sunAirMass);
    starlightTransmittanceOut = exp(-(rayleighOpticalDepth + mieOpticalDepth + ozoneOpticalDepth) * viewAirMass);

    if (twilightWeight <= 1.0e-5 || solarLuminosityScale <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }

    const float rayleighPhase = 0.75 * (1.0 + cosineScatteringAngle * cosineScatteringAngle);
    const float mieAsymmetry = referenceMieAsymmetry;
    const float mieAsymmetrySquared = mieAsymmetry * mieAsymmetry;
    const float mieDenominator = max(0.035, 1.0 + mieAsymmetrySquared - 2.0 * mieAsymmetry * cosineScatteringAngle);
    const float miePhase = 0.22 * (1.0 - mieAsymmetrySquared) / pow(mieDenominator, 1.5);

    const float3 rayleighSingleScatter = (1.0 - exp(-rayleighOpticalDepth * viewAirMass)) * rayleighPhase;
    const float3 mieSingleScatter =
        (1.0 - exp(-mieOpticalDepth * viewAirMass)) * miePhase * float3(0.92, 0.90, 0.87) * (1.0 + lowSunFactor * 0.65);
    const float3 multipleScatter =
        (1.0 - exp(-(rayleighOpticalDepth * 0.65 + mieOpticalDepth * 0.45) * viewAirMass)) *
        0.28 * exp(-ozoneOpticalDepth * sunAirMass * 0.8);

    const float horizonVisibilityMask = smoothstep(-0.08, 0.01, viewDirectionUnit.y);
    const float skyRadianceScale = 1.25 * twilightWeight * solarLuminosityScale * horizonVisibilityMask;
    return (
        solarTransmittanceOut * (rayleighSingleScatter + mieSingleScatter) +
        multipleScatter * max(float3(0.08, 0.08, 0.08), solarTransmittanceOut)
    ) * skyRadianceScale;
}

float3 evaluateDirectionalSkyRadiance(
    float3 viewDirectionUnit,
    SkyDomeUniforms uniforms,
    bool directSunVisible,
    out float solarDiscCoverage,
    out float3 skyDomeRadiance,
    out float3 starlightTransmittance,
    out float3 photosphereRadiance,
    float refractedDiscCoverage = -1.0,
    float unresolvedPhotosphereWeight = 0.0
) {
    const float3 sunDirectionUnit = normalize(uniforms.sunDirectionAndSolarScale.xyz);
    const float solarLuminosityScale = max(uniforms.sunDirectionAndSolarScale.w, 0.0);
    const bool isOrbitalGlobeView = uniforms.atmosphereAndExposure.z > 0.5;
    const bool enableSunDisc = directSunVisible && uniforms.atmosphereAndExposure.w > 0.5;
    float3 solarTransmittance = float3(1.0, 1.0, 1.0);
    starlightTransmittance = float3(1.0, 1.0, 1.0);
    skyDomeRadiance = float3(0.0, 0.0, 0.0);
    const float surfacePressureScale = uniforms.atmosphericSunDirectionAndPressureScale.w;
    if (surfacePressureScale > 0.0) {
        const float3 observerPositionMeters = uniforms.atmosphereObserverPositionAndRadius.xyz;
        const float planetRadiusMeters = uniforms.atmosphereObserverPositionAndRadius.w;
        const float densityScaleHeightMeters = uniforms.atmosphereAndExposure.x;
        const float observerAltitudeInScaleHeights =
            max(0.0, length(observerPositionMeters) - planetRadiusMeters) / densityScaleHeightMeters;
        // Blend the near-ground lighting approximation into the curved ray integral across 2–4 scale heights.
        const float shellWeight = isOrbitalGlobeView ? 1.0 : smoothstep(2.0, 4.0, observerAltitudeInScaleHeights);
        if (shellWeight < 1.0) {
            skyDomeRadiance = evaluateAtmosphericSkyRadiance(
                viewDirectionUnit, sunDirectionUnit,
                surfacePressureScale * exp(-observerAltitudeInScaleHeights), solarLuminosityScale,
                solarTransmittance, starlightTransmittance
            );
        }
        if (shellWeight > 0.0) {
            float3 shellTransmittance;
            const float3 shellRadiance = evaluateAtmosphericShellRadiance(
                viewDirectionUnit, uniforms.atmosphericSunDirectionAndPressureScale.xyz,
                solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
                densityScaleHeightMeters, surfacePressureScale, kSolarAngularRadiusRadians, shellTransmittance
            );
            skyDomeRadiance = lerp(skyDomeRadiance, shellRadiance, shellWeight);
            solarTransmittance = lerp(solarTransmittance, shellTransmittance, shellWeight);
            starlightTransmittance = lerp(starlightTransmittance, shellTransmittance, shellWeight);
        }
    }

    // Physical Sun disc with Eddington (1926) / Hestroffer & Magnan (1998) limb darkening & subtle inner corona.
    solarDiscCoverage = 0.0;
    photosphereRadiance = float3(0.0);
    float3 coronaRadiance = float3(0.0);
    if (enableSunDisc && solarLuminosityScale > 0.0) {
        const float angularDistanceRadians =
            2.0 * asin(min(1.0, 0.5 * length(viewDirectionUnit - sunDirectionUnit)));
        if (angularDistanceRadians < 0.14 || refractedDiscCoverage > 0.0) {
            if (refractedDiscCoverage >= 0.0) {
                solarDiscCoverage = refractedDiscCoverage;
            } else {
                const float edgeFilterWidthRadians = max(fwidth(angularDistanceRadians), 1.0e-4);
                solarDiscCoverage = 1.0 - smoothstep(
                    kSolarAngularRadiusRadians - edgeFilterWidthRadians * 0.6,
                    kSolarAngularRadiusRadians + edgeFilterWidthRadians * 0.6,
                    angularDistanceRadians
                );
            }

            const float normalizedDiscRadius = min(angularDistanceRadians / kSolarAngularRadiusRadians, 1.0);
            const float centerCosine = sqrt(max(0.0, 1.0 - normalizedDiscRadius * normalizedDiscRadius));
            // The projected disc mean of sqrt(1 - radius²) is 2/3. Use it when the
            // refracted disc spans few pixels so a change of raster phase cannot change its total radiance.
            const float cosineEmergenceAngle = lerp(centerCosine, 2.0 / 3.0, unresolvedPhotosphereWeight);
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
