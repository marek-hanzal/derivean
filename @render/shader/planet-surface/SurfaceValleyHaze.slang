// Closed-form exponential height-stratified local valley and canyon mist (Wenzel 2006 / SIGGRAPH 2006) modulated
// continuously by authoritative climatic humidity/aridity and Jendersie & d'Eon (SIGGRAPH 2023) HG + Draine Mie phase.
// Composed conservatively into terrain, clutter, and fluid aerial perspective without darkening skies or washing out
// near foreground rock. References: Wenzel (2006); Jendersie & d'Eon (2023); Draine (2003) (docs/credits.md).
#pragma once

#include "world/AtmosphericOpticalUniforms.slang"
#include "world/AtmosphericScatteringCommon.slang"
#include "world/MieScatteringPhase.slang"

void composeLocalValleyHeightHaze(
    float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters, float3 localObserverPositionMeters,
    float3 localSunDirectionUnit, float solarLuminosityScale, float planetRadiusMeters,
    float atmospherePressureScale, AtmosphericOpticalUniforms optics, float4 valleyHazeParameters,
    inout float3 airTransmittanceInOut, inout float3 airInscatterInOut,
    float precomputedViewDistanceMeters = -1.0, float precomputedSurfaceRadiusMeters = -1.0,
    float3 precomputedRadialUpUnit = float3(0.0, 0.0, 0.0), float precomputedNormalizedEyeHeight = -1.0,
    float precomputedObserverDensity = -1.0, float3 terrainBounceRadianceRgb = float3(0.0, 0.0, 0.0),
    bool deferNearFieldToVolumetricFog = false
) {
    const float valleyHazeScaleHeightMeters = valleyHazeParameters.w;
    if (atmospherePressureScale <= 0.0 || valleyHazeScaleHeightMeters <= 1.0) {
        return;
    }
    const float viewDistanceMeters =
        precomputedViewDistanceMeters > 0.0 ? precomputedViewDistanceMeters : length(surfaceOffsetFromEyeMeters);
    const float minimumValleyHazeDistanceMeters = deferNearFieldToVolumetricFog ? 380.0 : 35.0;
    if (viewDistanceMeters <= minimumValleyHazeDistanceMeters) {
        return;
    }

    const float climaticMoisture = saturate(valleyHazeParameters.x);
    const float climaticAridity = saturate(valleyHazeParameters.y);
    const float valleyFloorElevationMeters = valleyHazeParameters.z;

    const float surfaceRadiusMeters =
        precomputedSurfaceRadiusMeters > 0.0 ? precomputedSurfaceRadiusMeters : max(length(surfacePointMeters), 1.0);
    const float surfaceElevationMeters = surfaceRadiusMeters - planetRadiusMeters;
    const float surfaceHeightAboveFloorMeters = max(surfaceElevationMeters - valleyFloorElevationMeters, 0.0);
    const float inverseScaleHeight = 1.0 / max(valleyHazeScaleHeightMeters, 1.0);
    const float normalizedSurfaceHeight = min(surfaceHeightAboveFloorMeters * inverseScaleHeight, 32.0);

    float normalizedEyeHeight = precomputedNormalizedEyeHeight;
    float observerVerticalDensity = precomputedObserverDensity;
    if (normalizedEyeHeight < 0.0) {
        const float observerRadiusMeters = max(length(localObserverPositionMeters), 1.0);
        const float eyeHeightAboveFloorMeters =
            max((observerRadiusMeters - planetRadiusMeters) - valleyFloorElevationMeters, 0.0);
        normalizedEyeHeight = min(eyeHeightAboveFloorMeters * inverseScaleHeight, 32.0);
        observerVerticalDensity = exp(-normalizedEyeHeight);
    } else if (observerVerticalDensity < 0.0) {
        observerVerticalDensity = exp(-normalizedEyeHeight);
    }

    // Overflow-safe symmetric analytical integral of exp(-h(s) / H) along the view segment with exact horizontal limit.
    const float heightDifference = normalizedEyeHeight - normalizedSurfaceHeight;
    float meanVerticalDensity = 0.0;
    if (abs(heightDifference) > 1.0e-3) {
        meanVerticalDensity = (exp(-normalizedSurfaceHeight) - observerVerticalDensity) / heightDifference;
    } else {
        meanVerticalDensity = exp(-0.5 * (normalizedEyeHeight + normalizedSurfaceHeight));
    }
    meanVerticalDensity = clamp(meanVerticalDensity, 0.0, 1.0);
    if (meanVerticalDensity <= 1.0e-4) {
        return;
    }

    const float atmosphericPresence = smoothstep(0.0, 0.35, atmospherePressureScale);
    const float nearFieldFadeIn = deferNearFieldToVolumetricFog
                                      ? smoothstep(380.0, 620.0, viewDistanceMeters)
                                      : smoothstep(35.0, 190.0, viewDistanceMeters);
    const float climaticLoading = max(climaticMoisture, climaticAridity);
    const float baseExtinctionPerMeter = lerp(1.55e-4, 2.55e-4, climaticLoading) * atmosphericPresence;
    const float valleyOpticalDepth =
        min(baseExtinctionPerMeter * viewDistanceMeters * meanVerticalDensity * nearFieldFadeIn, 0.50);
    if (valleyOpticalDepth <= 1.0e-4) {
        return;
    }

    const float3 localViewDirectionUnit = surfaceOffsetFromEyeMeters / viewDistanceMeters;
    const float3 radialUpUnit =
        precomputedSurfaceRadiusMeters > 0.0 ? precomputedRadialUpUnit : (surfacePointMeters / surfaceRadiusMeters);
    const float solarZenithCosine = clamp(dot(radialUpUnit, localSunDirectionUnit), -1.0, 1.0);
    const float daylightWeight = smoothstep(-0.08, 0.24, solarZenithCosine);
    const float cosineScatteringAngle = clamp(dot(localViewDirectionUnit, localSunDirectionUnit), -1.0, 1.0);
    const float mistDropletDiameterMicrometers = lerp(8.5, 5.5, climaticAridity);
    const float forwardScatterPhase = evaluateBoundedJendersieDeonMiePhase(
        cosineScatteringAngle, mistDropletDiameterMicrometers, 8.0 * atmosphericInverseFourPi
    );
    const float forwardScatterGain = clamp(lerp(0.58, 2.15, saturate(forwardScatterPhase * 2.5)), 0.52, 2.15);

    const half3 planetarySkyTintRgb = half3(max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.25, 0.30, 0.38)));
    const half3 humidMistRgb = lerp(half3(0.56h, 0.72h, 0.94h), planetarySkyTintRgb, half(0.35h));
    const half3 aridDustHazeRgb =
        lerp(half3(0.90h, 0.72h, 0.56h), half3(1.00h, 0.82h, 0.62h), half(saturate(cosineScatteringAngle * 0.5 + 0.5)));
    const half3 baseHazeChromaticityRgb = lerp(humidMistRgb, aridDustHazeRgb, half(climaticAridity));

    const half twilightWarmthWeight = half((1.0 - smoothstep(0.05, 0.36, solarZenithCosine)) * daylightWeight);
    const half3 sunlightTintRgb = lerp(half3(1.00h, 0.96h, 0.90h), half3(1.00h, 0.74h, 0.52h), twilightWarmthWeight);
    const float effectiveSolarScale = max(solarLuminosityScale, 0.0) * referenceSolarIrradianceOverPi;
    const half sunlitScaleHalf = half(min(0.22 * effectiveSolarScale * daylightWeight * forwardScatterGain, 64000.0));
    const half ambientScaleHalf = half(min(0.075 * effectiveSolarScale * daylightWeight + 0.004 * atmosphericPresence, 64000.0));
    const half3 terrainBounceContributionRgb = clampLinearRadianceToSafeHalf3(terrainBounceRadianceRgb * 0.28);
    const half3 hazeSourceRadianceRgb =
        baseHazeChromaticityRgb *
            (sunlightTintRgb * sunlitScaleHalf + half3(ambientScaleHalf, ambientScaleHalf, ambientScaleHalf)) +
        terrainBounceContributionRgb;

    const half valleyTransmittance = half(exp(-valleyOpticalDepth));
    const half3 valleyInscatterRgb = hazeSourceRadianceRgb * (half(1.0h) - valleyTransmittance);

    // Radiative order: terrain -> lower-boundary valley mist -> upper-troposphere aerial perspective -> observer.
    airInscatterInOut = airInscatterInOut + airTransmittanceInOut * float3(valleyInscatterRgb);
    airTransmittanceInOut *= float(valleyTransmittance);
}
