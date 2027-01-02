#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"

// Computes horizontal photon-transport weight from sunlit atmosphere outside the lunar umbra cone
// (Shaw 1978, Applied Optics 17:272-276; Emde & Mayer 2007, ACP 7:2259-2270; docs/credits.md).
// Scales naturally with umbra width vs. atmospheric horizon scale: ~0.81 for modern Earth (~100 km umbra vs.
// ~465 km horizon transport length), decaying toward zero for wide close-Moon Hadean eclipses.
float evaluateEclipseUmbraHorizontalTransportWeight(
    EclipseGeometry eclipseGeometry, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarLuminosityScale, bool enableLunarEclipse
) {
    if (!enableLunarEclipse || solarLuminosityScale <= 0.0 ||
        eclipseGeometry.sunCenterAndRadius.w <= 0.0 || eclipseGeometry.moonCenterAndRadius.w <= 0.0) {
        return 0.0;
    }
    const float sunDistanceRadii = max(length(eclipseGeometry.sunCenterAndRadius.xyz), 1.0);
    const float moonDistanceRadii = max(length(eclipseGeometry.moonCenterAndRadius.xyz), 1.0);
    const float umbraHalfWidthRadii = max(
        0.0,
        eclipseGeometry.moonCenterAndRadius.w -
            moonDistanceRadii * (eclipseGeometry.sunCenterAndRadius.w / sunDistanceRadii)
    );
    const float atmosphericTransportScaleRadii =
        sqrt((4.0 * max(densityScaleHeightMeters, 1.0)) / max(planetRadiusMeters, 1.0));
    return exp(-umbraHalfWidthRadii / max(atmosphericTransportScaleRadii, 0.01));
}

// Pure value-returning (zero inout pointers) secondary horizontally transported twilight in-scattering inside the
// lunar umbra: returns float4(updatedTintWarmthColor, updatedMultiScatterScale). Warm Rayleigh-reddened 360-degree
// horizon glow along low-altitude grazing rays (|viewUpCosine| -> 0) transitions to deep cobalt-indigo twilight
// overhead (|viewUpCosine| -> 1) while keeping orbital nadir shadows dark.
float4 evaluateEclipseUmbraInscatterTintAndScale(
    float eclipseUmbraTransportWeight, float lunarSolarVisibility, float sampleSolarZenith,
    float rayleighDensity, float viewUpCosine, float referenceSolarIrradianceOverPi,
    float currentMultiScatterScale, float3 currentTintWarmthColor
) {
    if (eclipseUmbraTransportWeight <= 1.0e-4 || lunarSolarVisibility >= 0.999) {
        return float4(currentTintWarmthColor, currentMultiScatterScale);
    }
    const float eclipseDaylightFactor = smoothstep(-0.08, 0.25, sampleSolarZenith);
    const float eclipseShadowDepth = 1.0 - saturate(lunarSolarVisibility);
    const float umbraInscatterWeight = eclipseUmbraTransportWeight * eclipseShadowDepth * eclipseDaylightFactor;
    if (umbraInscatterWeight <= 1.0e-5) {
        return float4(currentTintWarmthColor, currentMultiScatterScale);
    }
    const float absoluteViewSlope = abs(viewUpCosine);
    const float horizonReddeningWeight = rayleighDensity * (1.0 - smoothstep(0.04, 0.28, absoluteViewSlope));
    const float3 umbraHorizonAmberTint = float3(1.00, 0.38, 0.02);
    const float3 umbraZenithIndigoTint = float3(0.24, 0.48, 1.00);
    const float3 umbraInscatterTint = lerp(umbraZenithIndigoTint, umbraHorizonAmberTint, horizonReddeningWeight);
    const float umbraAmbientFlux =
        lerp(0.024, 0.130, horizonReddeningWeight) * umbraInscatterWeight * referenceSolarIrradianceOverPi;
    const float combinedMultiScatter = currentMultiScatterScale + umbraAmbientFlux;
    const float3 combinedTint = combinedMultiScatter > 1.0e-7
        ? ((currentTintWarmthColor * currentMultiScatterScale + umbraInscatterTint * umbraAmbientFlux) /
           combinedMultiScatter)
        : currentTintWarmthColor;
    return float4(combinedTint, combinedMultiScatter);
}
