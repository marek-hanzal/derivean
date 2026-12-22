// Cohesive two-scale-height spherical atmospheric scattering, C0-continuous s = 0 split hyperbolic-sine raymarch
// quadrature with altitude-adapted Chapman limb scale, distance-ordered three-layer in-place cloud compositing,
// Delta-Eddington magma-ocean underglow, C-infinity monotonic Eddington angular gradients, true two-stream spectral
// downward diffuse penetration, directional warm-key/cool-fill surface lighting, and anisotropic volumetric ground
// fog (802 lines).
// References: Bruneton & Neyret (2008); Hillaire (2020); Chandrasekhar (1960); Eddington (1916);
// Meador & Weaver (1980); van de Hulst (1980) (docs/credits.md).
#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"
#include "world/AtmosphericOpticalUniforms.slang"

static const float atmosphereTopInScaleHeights = 12.0;

// Clausius-Clapeyron condensate/aerosol scale height relative to molecular Rayleigh gas scale height (Bruneton &
// Neyret 2008; Hillaire 2020): ~0.18 H_R in thin Earth-like tropospheres, lifting smoothly to 0.55 H_R in deep
// convecting Hadean steam and silicate-vapor atmospheres.
float atmosphericMieScaleHeightRatio(float multiScatterWeight) {
    return lerp(0.18, 0.55, saturate(multiScatterWeight));
}

// Cancellation-free inverse hyperbolic sine for smooth density-packed quadrature across closest approach.
float safeAtmosphericInverseHyperbolicSine(float value) {
    const float absoluteValue = abs(value);
    const float magnitude = log(absoluteValue + sqrt(absoluteValue * absoluteValue + 1.0));
    return value < 0.0 ? -magnitude : magnitude;
}

// Integrate molecular Rayleigh (x) and upper condensate Mie/absorption (y) normalized columns on one side of closest
// approach. Quadratic spacing concentrates samples where densities peak.
float2 integrateAtmosphericHalfColumn(
    float impactDistanceSquared, float startMeters, float endMeters, float planetRadiusMeters,
    float inverseRayleighScaleHeight, float inverseMieScaleHeight, bool includeMieColumn
) {
    static const int sampleCount = 6;
    const float intervalMeters = endMeters - startMeters;
    float rayleighColumn = 0.0;
    float mieColumn = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float fractionAtStart = float(sampleIndex) / float(sampleCount);
        const float fractionAtEnd = float(sampleIndex + 1) / float(sampleCount);
        const float leftMeters = startMeters + intervalMeters * fractionAtStart * fractionAtStart;
        const float rightMeters = startMeters + intervalMeters * fractionAtEnd * fractionAtEnd;
        const float sampleDistanceMeters = (leftMeters + rightMeters) * 0.5;
        const float stepWidthMeters = rightMeters - leftMeters;
        const float altitudeMeters = max(
            0.0, sqrt(impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters) - planetRadiusMeters
        );
        rayleighColumn += stepWidthMeters * exp(-altitudeMeters * inverseRayleighScaleHeight);
        if (includeMieColumn) {
            mieColumn += stepWidthMeters * exp(-altitudeMeters * inverseMieScaleHeight);
        }
    }
    return float2(rayleighColumn * inverseRayleighScaleHeight, mieColumn * inverseMieScaleHeight);
}

// C1-continuous analytic Chapman (1931) spherical-shell slant optical depth for shallow boundary-layer ground fog
// (H_fog << R_p), avoiding a third exponential inside the 6-sample Rayleigh/Mie quadrature loop while keeping exact
// symmetry across solarProjectionMeters == 0.0.
float evaluateAnalyticFogSunOpticalDepth(
    float sampleAltitudeMeters, float solarZenithCosine, float impactDistanceSquared, float solarProjectionMeters,
    float planetRadiusMeters, float fogVerticalOpticalDepth, float safeFogScaleHeightMeters
) {
    if (fogVerticalOpticalDepth <= 1.0e-7) {
        return 0.0;
    }
    const float inverseFogScaleHeight = 1.0 / safeFogScaleHeightMeters;
    const float chapmanHorizonFactor = sqrt(0.5 * atmosphericPi * planetRadiusMeters * inverseFogScaleHeight);
    const float fogDensity = exp(-sampleAltitudeMeters * inverseFogScaleHeight);
    const float slantFactor =
        chapmanHorizonFactor / (1.0 + chapmanHorizonFactor * abs(solarZenithCosine));
    const float outwardOpticalDepth = fogVerticalOpticalDepth * fogDensity * slantFactor;
    if (solarProjectionMeters >= 0.0) {
        return outwardOpticalDepth;
    }
    const float lowestAltitudeMeters = max(0.0, sqrt(impactDistanceSquared) - planetRadiusMeters);
    const float lowestFogDensity = exp(-lowestAltitudeMeters * inverseFogScaleHeight);
    return max(outwardOpticalDepth,
               2.0 * fogVerticalOpticalDepth * lowestFogDensity * chapmanHorizonFactor - outwardOpticalDepth);
}

float3 atmosphericShellSunTransmittance(
    float3 samplePositionMeters, float sampleRadiusSquared, float rayleighDensity, float mieDensity,
    float3 sunDirectionUnit, float solarAngularRadiusRadians, float planetRadiusMeters, float atmosphereRadiusMeters,
    float densityScaleHeightMeters, float mieScaleHeightRatio, float3 physicalRayleigh, float3 physicalMieAndAbsorption,
    bool applyHorizonDiscMask = true, float groundFogExtinctionPerMeter = 0.0, float groundFogScaleHeightMeters = 1200.0
) {
    const float safeSampleRadiusSquared = max(sampleRadiusSquared, 1.0);
    const float sampleRadiusMeters = sqrt(safeSampleRadiusSquared);
    const float solarZenithCosine = clamp(dot(samplePositionMeters, sunDirectionUnit) / sampleRadiusMeters, -1.0, 1.0);
    const float radiusRatio = planetRadiusMeters / sampleRadiusMeters;
    const float horizonZenithCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
    const float transitionHalfWidth = radiusRatio * max(0.0, solarAngularRadiusRadians);
    float visibleSolarFraction = 1.0;
    if (applyHorizonDiscMask) {
        visibleSolarFraction = transitionHalfWidth > 1.0e-7
            ? smoothstep(horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth,
                         solarZenithCosine)
            : (solarZenithCosine >= horizonZenithCosine ? 1.0 : 0.0);
        if (visibleSolarFraction <= 0.0) {
            return float3(0.0, 0.0, 0.0);
        }
    }

    const bool includeMieColumn =
        max(physicalMieAndAbsorption.x, max(physicalMieAndAbsorption.y, physicalMieAndAbsorption.z)) > 1.0e-7;
    const float safeFogScaleHeightMeters = max(groundFogScaleHeightMeters, 250.0);
    const float fogVerticalOpticalDepth = max(groundFogExtinctionPerMeter, 0.0) * safeFogScaleHeightMeters;
    const float safeMieRatio = clamp(mieScaleHeightRatio, 0.05, 1.0);
    const float solarProjectionMeters = max(solarZenithCosine, horizonZenithCosine) * sampleRadiusMeters;
    const float solarProjectionSquared = solarProjectionMeters * solarProjectionMeters;
    const float impactDistanceSquared = max(0.0, safeSampleRadiusSquared - solarProjectionSquared);
    const float exitDiscriminant = (atmosphereRadiusMeters * atmosphereRadiusMeters - safeSampleRadiusSquared) +
        solarProjectionSquared;
    const float exitMeters = sqrt(max(0.0, exitDiscriminant));

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseRayleighScaleHeight = 1.0 / safeScaleHeightMeters;
    const float inverseMieScaleHeight = inverseRayleighScaleHeight / safeMieRatio;
    const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
    const float fogOpticalDepth = evaluateAnalyticFogSunOpticalDepth(
        sampleAltitudeMeters, max(solarZenithCosine, horizonZenithCosine), impactDistanceSquared, solarProjectionMeters,
        planetRadiusMeters, fogVerticalOpticalDepth, safeFogScaleHeightMeters
    );

    float steepRayWeight = 0.0;
    float2 steepColumns = float2(0.0, 0.0);
    if (solarProjectionMeters > 0.0 && exitMeters > solarProjectionMeters) {
        const float cosineAtStart = solarProjectionMeters / sampleRadiusMeters;
        const float cosineAtExit = exitMeters / atmosphereRadiusMeters;
        const float relativeCosineChange = 1.0 - cosineAtStart / max(cosineAtExit, cosineAtStart);
        steepRayWeight = 1.0 - smoothstep(0.01, 0.02, relativeCosineChange);
        if (steepRayWeight > 0.0) {
            const float secantMean = 0.5 * (1.0 / cosineAtStart + 1.0 / cosineAtExit);
            const float verticalRayleighColumn = max(0.0, rayleighDensity - exp(-atmosphereTopInScaleHeights));
            const float verticalMieColumn = includeMieColumn
                ? max(0.0, mieDensity - exp(-atmosphereTopInScaleHeights / safeMieRatio))
                : 0.0;
            steepColumns = float2(verticalRayleighColumn * secantMean, verticalMieColumn * secantMean);
            if (steepRayWeight >= 1.0) {
                return visibleSolarFraction *
                    exp(-(physicalRayleigh * steepColumns.x + physicalMieAndAbsorption * steepColumns.y +
                          float3(fogOpticalDepth, fogOpticalDepth, fogOpticalDepth)));
            }
        }
    }

    float2 normalizedColumns = integrateAtmosphericHalfColumn(
        impactDistanceSquared, max(0.0, solarProjectionMeters), max(solarProjectionMeters, exitMeters),
        planetRadiusMeters, inverseRayleighScaleHeight, inverseMieScaleHeight, includeMieColumn
    );
    if (solarProjectionMeters < 0.0) {
        normalizedColumns += integrateAtmosphericHalfColumn(
            impactDistanceSquared, 0.0, -solarProjectionMeters,
            planetRadiusMeters, inverseRayleighScaleHeight, inverseMieScaleHeight, includeMieColumn
        );
    }
    const float2 finalColumns = lerp(normalizedColumns, steepColumns, steepRayWeight);
    return visibleSolarFraction *
        exp(-(physicalRayleigh * finalColumns.x + physicalMieAndAbsorption * finalColumns.y +
              float3(fogOpticalDepth, fogOpticalDepth, fogOpticalDepth)));
}

// Two-stream conservative Eddington downward diffuse transmission (Eddington 1916; Chandrasekhar 1960;
// Meador & Weaver 1980): T_diff(lambda, mu_eff) = min(1.0, (1.0 + 1.5 * mu_eff) / (1.0 + 0.75 * tau)),
// strictly bounded <= 1.0 with zero ad-hoc inflation so dense 50-100 bar CO2 atmospheres preserve true
// spectral Rayleigh filtering without violating conservative flux limits.
float3 evaluateAtmosphericTopDownPenetration(
    float3 transportAbove, float multiScatterWeight, float effectiveSolarZenithCosine = 0.5
) {
    const float3 clampedTransport = max(transportAbove, float3(0.0, 0.0, 0.0));
    const float conservativeEddingtonNumerator = 1.0 + 1.5 * saturate(effectiveSolarZenithCosine);
    const float3 eddingtonTransmission = min(
        float3(1.0, 1.0, 1.0),
        conservativeEddingtonNumerator / (float3(1.0, 1.0, 1.0) + 0.75 * clampedTransport)
    );
    return lerp(float3(1.0, 1.0, 1.0), eddingtonTransmission, saturate(multiScatterWeight));
}

// Evaluates two-scale-height Beer-Lambert spectral direct solar transmittance and directional hemispherical sky-dome
// diffuse tint at a surface point (exact (1,1,1)/(0,0,0) in vacuum; molten golden-orange key sun contrasted against
// cool Rayleigh twilight blue shadow fill on thin atmospheres, and warm Chandrasekhar-filtered amber under dense
// >20 bar overcast atmospheres).
void evaluateSurfaceAtmosphericLighting(
    float3 surfacePositionMeters, float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters,
    float densityScaleHeightMeters, float surfacePressureScale, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, float horizonSkyVisibility,
    out float3 directSunTransmittanceOut, out float3 skyDomeTintOut
) {
    directSunTransmittanceOut = float3(1.0, 1.0, 1.0);
    skyDomeTintOut = float3(0.0, 0.0, 0.0);
    if (surfacePressureScale <= 0.0) {
        return;
    }
    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption = physicalMie + physicalAbsorption;
    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float3 multiScatterTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));

    const float groundFogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    const float groundFogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
    const float groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float surfaceRadiusSquared = dot(surfacePositionMeters, surfacePositionMeters);
    const float surfaceRadiusMeters = sqrt(max(surfaceRadiusSquared, 1.0));
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
    const float surfaceRayleighDensity = exp(-surfaceAltitudeMeters / safeScaleHeightMeters);
    const float surfaceMieDensity = exp(-surfaceAltitudeMeters / (safeScaleHeightMeters * mieScaleHeightRatio));
    const float surfaceFogDensity = exp(-surfaceAltitudeMeters / groundFogScaleHeightMeters);
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;

    // Surface callers (PlanetSurface, DynamicSurfaceVoxel) already apply exact evaluateSolarDiscHorizonFraction, so
    // evaluate pure Beer-Lambert atmospheric transmittance without squaring the half-set solar disc at the limb.
    directSunTransmittanceOut = atmosphericShellSunTransmittance(
        surfacePositionMeters, surfaceRadiusSquared, surfaceRayleighDensity, surfaceMieDensity, sunDirectionUnit,
        solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
        mieScaleHeightRatio, physicalRayleigh, physicalMieAndAbsorption, false, groundFogExtinctionPerMeter,
        groundFogScaleHeightMeters
    );

    const float3 surfaceUpUnit = surfacePositionMeters / surfaceRadiusMeters;
    const float solarZenithCosine = clamp(dot(surfaceUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float3 horizontalSunVector = sunDirectionUnit - surfaceUpUnit * solarZenithCosine;
    const float horizontalSunLength = length(horizontalSunVector);
    const float3 horizontalSunUnit =
        horizontalSunLength > 1.0e-5 ? (horizontalSunVector / horizontalSunLength) : sunDirectionUnit;
    // Hemispherical cosine alignment toward the sunset/sunrise horizon: 1.0 on sunward slopes, 0.5 on open flat
    // plains, and 0.0 on anti-solar cliff faces facing deep into twilight shadow.
    const float sunwardHemisphere = 0.5 + 0.5 * clamp(dot(surfaceNormalUnit, horizontalSunUnit), -1.0, 1.0);

    const float3 denseTwilightWarmth = lerp(
        float3(1.0, 1.0, 1.0),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, solarZenithCosine)),
        multiScatterWeight
    );
    const float3 surfaceTransportAbove =
        physicalRayleigh * surfaceRayleighDensity + physicalMie * ((1.0 - mieAsymmetry) * surfaceMieDensity) +
        float3(groundFogVerticalOpticalDepth * ((1.0 - mieAsymmetry) * surfaceFogDensity));
    const float3 topDownPenetration =
        evaluateAtmosphericTopDownPenetration(surfaceTransportAbove, multiScatterWeight, max(solarZenithCosine, 0.0));

    // Two-lobe hemispherical twilight sky-dome irradiance on thin atmospheres: cool sapphire Rayleigh zenith/anti-solar
    // dome paired with a Beer-Lambert reddened golden-hour horizon lobe weighted by sunward hemisphere and horizon
    // visibility (deep crater bowls see only cool zenith; exposed rims and plains glow golden-peach).
    const float thinGoldenHourWeight =
        (1.0 - multiScatterWeight) * smoothstep(-0.07, 0.03, solarZenithCosine) *
        (1.0 - smoothstep(0.06, 0.34, solarZenithCosine));
    const float3 twilightCoolShift = lerp(
        float3(0.72, 0.86, 1.14), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.18, solarZenithCosine)
    );
    const float3 coolSkyFill = multiScatterTint * lerp(twilightCoolShift, float3(1.0, 1.0, 1.0), multiScatterWeight);

    const float directPeak = max(directSunTransmittanceOut.x, max(directSunTransmittanceOut.y, directSunTransmittanceOut.z));
    const float3 afterglowChromaticity = exp(-physicalRayleigh * 26.0);
    const float afterglowPeak = max(afterglowChromaticity.x, max(afterglowChromaticity.y, afterglowChromaticity.z));
    const float3 normalizedAfterglow =
        afterglowPeak > 1.0e-5 ? (afterglowChromaticity / afterglowPeak) : float3(1.0, 0.55, 0.25);
    const float3 normalizedDirect = directSunTransmittanceOut / max(directPeak, 1.0e-6);
    const float directChromaticityWeight = smoothstep(1.0e-3, 1.5e-2, directPeak);
    const float3 rawHorizonChromaticity = lerp(normalizedAfterglow, normalizedDirect, directChromaticityWeight);
    const float3 sunsetHorizonGlow = lerp(rawHorizonChromaticity, float3(1.0, 0.52, 0.16), 0.25);

    const float clampedHorizonVisibility = saturate(horizonSkyVisibility);
    const float zenithDimming = lerp(1.0, 0.45, thinGoldenHourWeight * sunwardHemisphere * clampedHorizonVisibility);
    const float horizonLobeGain = 1.65 * thinGoldenHourWeight * sunwardHemisphere * clampedHorizonVisibility;
    const float3 directionalSkyTint = coolSkyFill * zenithDimming + sunsetHorizonGlow * horizonLobeGain;
    skyDomeTintOut = directionalSkyTint * topDownPenetration * denseTwilightWarmth;
}

struct AtmosphericOrderedCloudLayer {
    bool active;
    float splitRayMeters;
    float3 radiance;
    float transmittance;
};

void swapOrderedCloudLayersIfOutOfOrder(
    inout AtmosphericOrderedCloudLayer firstLayer, inout AtmosphericOrderedCloudLayer secondLayer
) {
    const bool shouldSwap =
        (!firstLayer.active && secondLayer.active) ||
        (firstLayer.active && secondLayer.active && secondLayer.splitRayMeters < firstLayer.splitRayMeters);
    if (shouldSwap) {
        const AtmosphericOrderedCloudLayer temporaryLayer = firstLayer;
        firstLayer = secondLayer;
        secondLayer = temporaryLayer;
    }
}

void sortThreeOrderedCloudLayers(
    inout AtmosphericOrderedCloudLayer layer0, inout AtmosphericOrderedCloudLayer layer1,
    inout AtmosphericOrderedCloudLayer layer2
) {
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);
    swapOrderedCloudLayersIfOutOfOrder(layer1, layer2);
    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);
}

float3 compositeThreeOrderedCloudLayersOnly(
    AtmosphericOrderedCloudLayer layer0, AtmosphericOrderedCloudLayer layer1, AtmosphericOrderedCloudLayer layer2,
    out float3 combinedTransmittanceOut
) {
    sortThreeOrderedCloudLayers(layer0, layer1, layer2);
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float accumulatedTransmittance = 1.0;
    if (layer0.active) {
        accumulatedRadiance += accumulatedTransmittance * layer0.radiance;
        accumulatedTransmittance *= layer0.transmittance;
    }
    if (layer1.active) {
        accumulatedRadiance += accumulatedTransmittance * layer1.radiance;
        accumulatedTransmittance *= layer1.transmittance;
    }
    if (layer2.active) {
        accumulatedRadiance += accumulatedTransmittance * layer2.radiance;
        accumulatedTransmittance *= layer2.transmittance;
    }
    combinedTransmittanceOut = float3(accumulatedTransmittance, accumulatedTransmittance, accumulatedTransmittance);
    return accumulatedRadiance;
}

// Integrates a bounded ray segment [segmentStartMeters, segmentEndMeters] (in closest-point ray coordinates) with
// C0-continuous hyperbolic-sine density-aware spacing (zero value jump across viewUpCosine == 0.0), two-scale-height
// Rayleigh/Mie stratification, distance-ordered three-layer in-place cloud compositing, co-located anisotropic
// exponential volumetric ground fog, C-infinity monotonic Chandrasekhar/Eddington zenith-horizon gradient, spectral
// downward diffuse penetration, and day/night Delta-Eddington magma-ocean underglow.
float3 evaluateAtmosphericShellSegment(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 closestPointMeters, float impactDistanceSquared, float segmentStartMeters, float segmentEndMeters,
    float planetRadiusMeters, float densityScaleHeightMeters, float spacingScaleMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, int sampleCount,
    out float3 segmentTotalTransmittance,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    bool enableLocalGroundFog = true,
    float3 cloudRadiance = float3(0.0, 0.0, 0.0), float cloudTransmittance = 1.0, float cloudSplitRayMeters = -1.0e30,
    float3 nearHighCloudRadiance = float3(0.0, 0.0, 0.0), float nearHighCloudTransmittance = 1.0,
    float nearHighCloudSplitRayMeters = -1.0e30,
    float3 farHighCloudRadiance = float3(0.0, 0.0, 0.0), float farHighCloudTransmittance = 1.0,
    float farHighCloudSplitRayMeters = -1.0e30
) {
    segmentTotalTransmittance = float3(1.0, 1.0, 1.0);
    if (segmentEndMeters <= segmentStartMeters || sampleCount <= 0) {
        return float3(0.0, 0.0, 0.0);
    }

    AtmosphericOrderedCloudLayer layer0;
    layer0.active = cloudSplitRayMeters >= segmentStartMeters &&
        (cloudTransmittance < 0.999999 || max(cloudRadiance.x, max(cloudRadiance.y, cloudRadiance.z)) > 0.0);
    layer0.splitRayMeters = cloudSplitRayMeters;
    layer0.radiance = cloudRadiance;
    layer0.transmittance = cloudTransmittance;

    AtmosphericOrderedCloudLayer layer1;
    layer1.active = nearHighCloudSplitRayMeters >= segmentStartMeters &&
        (nearHighCloudTransmittance < 0.999999 ||
         max(nearHighCloudRadiance.x, max(nearHighCloudRadiance.y, nearHighCloudRadiance.z)) > 0.0);
    layer1.splitRayMeters = nearHighCloudSplitRayMeters;
    layer1.radiance = nearHighCloudRadiance;
    layer1.transmittance = nearHighCloudTransmittance;

    AtmosphericOrderedCloudLayer layer2;
    layer2.active = farHighCloudSplitRayMeters >= segmentStartMeters &&
        (farHighCloudTransmittance < 0.999999 ||
         max(farHighCloudRadiance.x, max(farHighCloudRadiance.y, farHighCloudRadiance.z)) > 0.0);
    layer2.splitRayMeters = farHighCloudSplitRayMeters;
    layer2.radiance = farHighCloudRadiance;
    layer2.transmittance = farHighCloudTransmittance;

    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption = physicalMie + physicalAbsorption;
    const float3 physicalExtinction = physicalRayleigh + physicalMieAndAbsorption;
    const float fogExtinctionPerMeter =
        enableLocalGroundFog ? max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0) : 0.0;
    const bool hasLocalGroundFog = fogExtinctionPerMeter > 1.0e-9;
    if (max(physicalExtinction.x, max(physicalExtinction.y, physicalExtinction.z)) <= 1.0e-7 && !hasLocalGroundFog) {
        return compositeThreeOrderedCloudLayersOnly(layer0, layer1, layer2, segmentTotalTransmittance);
    }

    sortThreeOrderedCloudLayers(layer0, layer1, layer2);

    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float3 multiScatterTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;
    const float3 fogAlbedo = max(optics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.0, 0.0, 0.0));
    const float groundFogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
    const float inverseFogScaleHeight = 1.0 / groundFogScaleHeightMeters;
    const float sunGroundFogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    const float groundFogVerticalOpticalDepth = sunGroundFogExtinctionPerMeter * groundFogScaleHeightMeters;

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    // Strictly 4*pi-normalized scattering phase functions (spherical integral == 1.0) paired with physical
    // collimated solar irradiance E_sun = referenceSolarIrradianceScale = 1.15 * pi.
    const float rayleighPhase =
        (3.0 / (16.0 * atmosphericPi)) * (1.0 + cosineScatteringAngle * cosineScatteringAngle);
    const float mieAsymmetrySquared = mieAsymmetry * mieAsymmetry;
    const float miePhase = (1.0 - mieAsymmetrySquared) * atmosphericInverseFourPi /
        pow(max(1.0 + mieAsymmetrySquared - 2.0 * mieAsymmetry * cosineScatteringAngle, 1.0e-4), 1.5);
    const float fogForwardPhase = lerp(atmosphericInverseFourPi, min(miePhase, 5.0 * atmosphericInverseFourPi), 0.65);

    // Broad forward-peaked diffuse solar aureole for optically thick skies (van de Hulst 1980), strictly zero at >= 90 deg.
    const float aureoleExponent = lerp(4.0, 2.2, multiScatterWeight);
    const float diffuseAureoleShape = pow(max(0.0, cosineScatteringAngle), aureoleExponent);
    const float aureoleStrength = (0.32 + 0.28 * mieAsymmetry) * diffuseAureoleShape;

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float inverseMieScaleHeight = inverseScaleHeight / mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float multiScatterGain = 0.45;

    // C0-continuous hyperbolic-sine quadrature centered at the lowest-altitude ray point s_low = clamp(0, start, end):
    // automatically concentrates samples where density peaks and remains uniform on short rays with zero jump at pitch == 0.
    const float lowestRayMeters = clamp(0.0, segmentStartMeters, segmentEndMeters);
    const float safeSpacingScaleMeters = max(spacingScaleMeters, 15000.0);
    const float inverseSpacingScale = 1.0 / safeSpacingScaleMeters;
    const float hyperbolicStart =
        safeAtmosphericInverseHyperbolicSine((segmentStartMeters - lowestRayMeters) * inverseSpacingScale);
    const float hyperbolicEnd =
        safeAtmosphericInverseHyperbolicSine((segmentEndMeters - lowestRayMeters) * inverseSpacingScale);
    const float hyperbolicStep = (hyperbolicEnd - hyperbolicStart) / float(sampleCount);
    float positiveExponential = exp(hyperbolicStart);
    float negativeExponential = 1.0 / max(positiveExponential, 1.0e-30);
    const float stepPositiveExponential = exp(hyperbolicStep);
    const float stepNegativeExponential = 1.0 / stepPositiveExponential;

    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    bool layer0Applied = false;
    bool layer1Applied = false;
    bool layer2Applied = false;

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float leftMeters = (sampleIndex == 0)
            ? segmentStartMeters
            : (lowestRayMeters + 0.5 * safeSpacingScaleMeters * (positiveExponential - negativeExponential));
        positiveExponential *= stepPositiveExponential;
        negativeExponential *= stepNegativeExponential;
        const float rightMeters = (sampleIndex == sampleCount - 1)
            ? segmentEndMeters
            : (lowestRayMeters + 0.5 * safeSpacingScaleMeters * (positiveExponential - negativeExponential));

        const float stepMeters = max(0.0, rightMeters - leftMeters);
        const float sampleDistanceMeters = 0.5 * (leftMeters + rightMeters);
        const float sampleRadiusSquared = impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters;
        const float sampleRadiusMeters = sqrt(sampleRadiusSquared);
        const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
        const float rayleighDensity = exp(-sampleAltitudeMeters * inverseScaleHeight);
        const float mieDensity = exp(-sampleAltitudeMeters * inverseMieScaleHeight);
        const float3 rayleighExtinctionPerMeter = physicalRayleigh * (rayleighDensity * inverseScaleHeight);
        const float3 mieExtinctionPerMeter = physicalMie * (mieDensity * inverseMieScaleHeight);
        const float3 absorptionExtinctionPerMeter = physicalAbsorption * (mieDensity * inverseMieScaleHeight);
        const float3 airExtinctionPerMeter =
            rayleighExtinctionPerMeter + mieExtinctionPerMeter + absorptionExtinctionPerMeter;
        const float fogDensity =
            (hasLocalGroundFog || sunGroundFogExtinctionPerMeter > 1.0e-9)
                ? exp(-sampleAltitudeMeters * inverseFogScaleHeight)
                : 0.0;
        const float fogExtinctionSample = hasLocalGroundFog ? (fogExtinctionPerMeter * fogDensity) : 0.0;
        const float3 totalExtinctionPerMeter =
            airExtinctionPerMeter + float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 safeTotalExtinction = max(totalExtinctionPerMeter, float3(1.0e-12, 1.0e-12, 1.0e-12));
        // True air single-scattering albedo share (excludes pure absorption so absorbing aerosols never emit multi-scatter).
        const float3 localAirSingleScatter =
            (rayleighExtinctionPerMeter + mieExtinctionPerMeter) / safeTotalExtinction;
        const float3 fogShare = hasLocalGroundFog
            ? (float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample) / safeTotalExtinction)
            : float3(0.0, 0.0, 0.0);

        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleDistanceMeters;
        const float inverseSampleRadius = 1.0 / max(sampleRadiusMeters, 1.0);
        const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseSampleRadius;

        float3 combinedSourceRadiance = float3(0.0, 0.0, 0.0);
        if (solarLuminosityScale > 0.0) {
            float lunarSolarVisibility = 1.0;
            if (enableLunarEclipse) {
                const float3 samplePointInRadii = samplePosition * inversePlanetRadius;
                lunarSolarVisibility = evaluateVisibleSolarDiscFraction(
                    eclipseGeometry.sunCenterAndRadius.xyz - samplePointInRadii,
                    eclipseGeometry.sunCenterAndRadius.w,
                    eclipseGeometry.moonCenterAndRadius.xyz - samplePointInRadii,
                    eclipseGeometry.moonCenterAndRadius.w
                );
            }
            const float3 sunlight = lunarSolarVisibility * atmosphericShellSunTransmittance(
                samplePosition, sampleRadiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
                solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
                mieScaleHeightRatio, physicalRayleigh, physicalMieAndAbsorption, true,
                sunGroundFogExtinctionPerMeter, groundFogScaleHeightMeters
            );
            const float sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseSampleRadius;
            const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, sampleSolarZenith) * lunarSolarVisibility;
            // C-infinity monotonic Chandrasekhar (1960) / Eddington (1916) zenith-to-horizon diffuse brightness plus
            // true two-stream downward penetration T_diff(lambda). Smooth hyperbolic ramp eliminates the V-trough Mach
            // band across viewUpCosine == 0.0 on both sky and terrain, while T_diff filters the forward solar aureole
            // so dense 65 bar sunrise/sunset skies and mist stay warm amber-gold instead of pale cyan-white.
            const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));
            const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothUpward, multiScatterWeight);
            const float3 transportAbove =
                physicalRayleigh * rayleighDensity + physicalMie * ((1.0 - mieAsymmetry) * mieDensity) +
                float3(groundFogVerticalOpticalDepth * ((1.0 - mieAsymmetry) * fogDensity));
            const float3 topDownPenetration =
                evaluateAtmosphericTopDownPenetration(transportAbove, multiScatterWeight, max(sampleSolarZenith, 0.0));
            const float3 denseTwilightWarmth = lerp(
                float3(1.0, 1.0, 1.0),
                lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, sampleSolarZenith)),
                multiScatterWeight
            );
            const float solarAureole =
                aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith) * lunarSolarVisibility;

            const float3 singleScatter =
                ((rayleighExtinctionPerMeter * rayleighPhase + mieExtinctionPerMeter * miePhase) /
                 safeTotalExtinction) * (sunlight * referenceSolarIrradianceScale);
            const float3 multiScatter = multiScatterTint * denseTwilightWarmth *
                (multiScatterWeight * multiScatterGain *
                 (diffuseSolarVisibility * eddingtonGradient + solarAureole) * topDownPenetration *
                 referenceSolarIrradianceOverPi);
            const float3 fogSolarSource = fogAlbedo * (
                sunlight * (fogForwardPhase * referenceSolarIrradianceScale) + multiScatter +
                multiScatterTint * denseTwilightWarmth *
                    ((1.0 - multiScatterWeight) * 0.16 * diffuseSolarVisibility * referenceSolarIrradianceOverPi)
            );
            combinedSourceRadiance += (singleScatter + localAirSingleScatter * multiScatter + fogShare * fogSolarSource) *
                solarLuminosityScale;
        }
        if (hasThermalUnderglow) {
            const float belowRayleighFraction = saturate(1.0 - rayleighDensity);
            const float belowMieFraction = saturate(1.0 - mieDensity);
            const float belowFogFraction = saturate(1.0 - fogDensity);
            const float3 transportBelow =
                physicalRayleigh * belowRayleighFraction + physicalMie * ((1.0 - mieAsymmetry) * belowMieFraction) +
                float3(groundFogVerticalOpticalDepth * ((1.0 - mieAsymmetry) * belowFogFraction));
            const float3 upwardDiffuseTransmittance =
                exp(-1.66 * physicalAbsorption * belowMieFraction) /
                (float3(1.0, 1.0, 1.0) + 0.75 * transportBelow);
            // C-infinity monotonic Eddington bottom-lit profile for incandescent magma oceans (zero V-cusp at 0.0).
            const float smoothThermalUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));
            const float thermalHorizonFactor = lerp(1.0, 1.22 - 0.64 * smoothThermalUpward, multiScatterWeight);
            const float3 thermalBase =
                lowerThermalRadiance * (0.45 * thermalHorizonFactor * upwardDiffuseTransmittance);
            combinedSourceRadiance += localAirSingleScatter * thermalBase + fogShare * (thermalBase * fogAlbedo);
        }

        const bool applyLayer0Here =
            layer0.active && !layer0Applied && (layer0.splitRayMeters <= rightMeters || sampleIndex == sampleCount - 1);
        const bool applyLayer1Here =
            layer1.active && !layer1Applied && (layer1.splitRayMeters <= rightMeters || sampleIndex == sampleCount - 1);
        const bool applyLayer2Here =
            layer2.active && !layer2Applied && (layer2.splitRayMeters <= rightMeters || sampleIndex == sampleCount - 1);
        if (applyLayer0Here || applyLayer1Here || applyLayer2Here) {
            float cursorMeters = leftMeters;
            if (applyLayer0Here) {
                const float splitMeters = clamp(layer0.splitRayMeters, cursorMeters, rightMeters);
                const float segmentStepMeters = max(0.0, splitMeters - cursorMeters);
                const float3 segmentPartTransmittance = exp(-totalExtinctionPerMeter * segmentStepMeters);
                accumulatedRadiance +=
                    segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentPartTransmittance) *
                    combinedSourceRadiance;
                segmentTotalTransmittance *= segmentPartTransmittance;

                accumulatedRadiance += segmentTotalTransmittance * layer0.radiance;
                segmentTotalTransmittance *= layer0.transmittance;
                cursorMeters = splitMeters;
                layer0Applied = true;
            }
            if (applyLayer1Here) {
                const float splitMeters = clamp(layer1.splitRayMeters, cursorMeters, rightMeters);
                const float segmentStepMeters = max(0.0, splitMeters - cursorMeters);
                const float3 segmentPartTransmittance = exp(-totalExtinctionPerMeter * segmentStepMeters);
                accumulatedRadiance +=
                    segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentPartTransmittance) *
                    combinedSourceRadiance;
                segmentTotalTransmittance *= segmentPartTransmittance;

                accumulatedRadiance += segmentTotalTransmittance * layer1.radiance;
                segmentTotalTransmittance *= layer1.transmittance;
                cursorMeters = splitMeters;
                layer1Applied = true;
            }
            if (applyLayer2Here) {
                const float splitMeters = clamp(layer2.splitRayMeters, cursorMeters, rightMeters);
                const float segmentStepMeters = max(0.0, splitMeters - cursorMeters);
                const float3 segmentPartTransmittance = exp(-totalExtinctionPerMeter * segmentStepMeters);
                accumulatedRadiance +=
                    segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentPartTransmittance) *
                    combinedSourceRadiance;
                segmentTotalTransmittance *= segmentPartTransmittance;

                accumulatedRadiance += segmentTotalTransmittance * layer2.radiance;
                segmentTotalTransmittance *= layer2.transmittance;
                cursorMeters = splitMeters;
                layer2Applied = true;
            }
            const float remainingMeters = max(0.0, rightMeters - cursorMeters);
            const float3 remainingTransmittance = exp(-totalExtinctionPerMeter * remainingMeters);
            accumulatedRadiance +=
                segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - remainingTransmittance) * combinedSourceRadiance;
            segmentTotalTransmittance *= remainingTransmittance;
        } else {
            const float3 segmentTransmittance = exp(-totalExtinctionPerMeter * stepMeters);
            accumulatedRadiance +=
                segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentTransmittance) * combinedSourceRadiance;
            segmentTotalTransmittance *= segmentTransmittance;
        }
        if (max(segmentTotalTransmittance.x, max(segmentTotalTransmittance.y, segmentTotalTransmittance.z)) < 1.0e-7) {
            break;
        }
    }

    return accumulatedRadiance;
}

float3 evaluateAtmosphericShellRadiance(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float surfacePressureScale, float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics,
    out float3 viewTransmittance, float visibleSurfaceDistanceMeters = -1.0,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    bool enableLocalGroundFog = true,
    float3 cloudRadiance = float3(0.0, 0.0, 0.0), float cloudTransmittance = 1.0, float cloudHitDistanceMeters = -1.0,
    float3 nearHighCloudRadiance = float3(0.0, 0.0, 0.0), float nearHighCloudTransmittance = 1.0,
    float nearHighCloudHitDistanceMeters = -1.0,
    float3 farHighCloudRadiance = float3(0.0, 0.0, 0.0), float farHighCloudTransmittance = 1.0,
    float farHighCloudHitDistanceMeters = -1.0,
    float explicitOccluderRadiusMeters = -1.0
) {
    viewTransmittance = float3(1.0, 1.0, 1.0);
    if (surfacePressureScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float observerRadiusMeters = length(observerPositionMeters);
    const float observerAltitudeMeters = max(0.0, observerRadiusMeters - planetRadiusMeters);
    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);
    const float atmosphereDiscriminant = atmosphereRadiusMeters * atmosphereRadiusMeters - impactDistanceSquared;

    AtmosphericOrderedCloudLayer fallbackLayer0;
    fallbackLayer0.active = cloudHitDistanceMeters >= 0.0;
    fallbackLayer0.splitRayMeters = cloudHitDistanceMeters;
    fallbackLayer0.radiance = cloudRadiance;
    fallbackLayer0.transmittance = cloudTransmittance;
    AtmosphericOrderedCloudLayer fallbackLayer1;
    fallbackLayer1.active = nearHighCloudHitDistanceMeters >= 0.0;
    fallbackLayer1.splitRayMeters = nearHighCloudHitDistanceMeters;
    fallbackLayer1.radiance = nearHighCloudRadiance;
    fallbackLayer1.transmittance = nearHighCloudTransmittance;
    AtmosphericOrderedCloudLayer fallbackLayer2;
    fallbackLayer2.active = farHighCloudHitDistanceMeters >= 0.0;
    fallbackLayer2.splitRayMeters = farHighCloudHitDistanceMeters;
    fallbackLayer2.radiance = farHighCloudRadiance;
    fallbackLayer2.transmittance = farHighCloudTransmittance;

    if (atmosphereDiscriminant <= 0.0) {
        return compositeThreeOrderedCloudLayersOnly(
            fallbackLayer0, fallbackLayer1, fallbackLayer2, viewTransmittance
        );
    }

    const float atmosphereHalfChordMeters = sqrt(atmosphereDiscriminant);
    const float startMeters = max(observerProjectionMeters, -atmosphereHalfChordMeters);
    float endMeters = atmosphereHalfChordMeters;
    if (visibleSurfaceDistanceMeters >= 0.0) {
        endMeters = min(endMeters, observerProjectionMeters + visibleSurfaceDistanceMeters);
    } else {
        // Never clip behind the observer when standing inside a sub-datum ocean basin or deep trench; orbital views
        // (observerRadius >> planetRadius + 10 km) keep exact solid-planet occlusion while respecting real sub-datum
        // ocean basins when explicitOccluderRadiusMeters is provided.
        const float requestedOccluderRadiusMeters =
            explicitOccluderRadiusMeters > 0.0 ? explicitOccluderRadiusMeters : planetRadiusMeters;
        const float effectiveOccluderRadiusMeters =
            min(requestedOccluderRadiusMeters, max(observerRadiusMeters - 10000.0, 1.0));
        const float surfaceDiscriminant =
            effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - impactDistanceSquared;
        if (observerProjectionMeters < 0.0 && surfaceDiscriminant > 0.0) {
            endMeters = -sqrt(surfaceDiscriminant);
        }
    }
    if (endMeters <= startMeters) {
        return compositeThreeOrderedCloudLayersOnly(
            fallbackLayer0, fallbackLayer1, fallbackLayer2, viewTransmittance
        );
    }

    // Smoothly ramp per-half-chord quadrature density (8..16 over 2..9 km) and hyperbolic-sine spacing scale (2 H ->
    // 14 H over 1..20 km) with observer altitude (uniform across all pixels in a frame: zero low-altitude cost
    // increase below 750 m and smooth sub-percent limb accuracy already in place before the 10 km occluder onset).
    const float highAltitudeBlend = smoothstep(1000.0, 20000.0, observerAltitudeMeters);
    const float spacingScaleMeters = lerp(
        max(2.0 * safeScaleHeightMeters, 15000.0),
        max(14.0 * safeScaleHeightMeters, 100000.0),
        highAltitudeBlend
    );
    const int baseSampleCount = 8 + int(clamp(floor((observerAltitudeMeters - 1000.0) / 1000.0), 0.0, 8.0));
    int sampleCount = baseSampleCount;
    if (visibleSurfaceDistanceMeters >= 0.0) {
        // Scale bounded-surface aerial perspective sample count continuously from path length and peak optical depth
        // so optically thick 65 bar atmospheres never integrate large per-step optical depths or jump across hard
        // distance thresholds (early-out at transmittance < 1e-7 keeps dense-atmosphere cost bounded).
        const float segmentLengthMeters = max(0.0, endMeters - startMeters);
        const float lowestRayMeters = clamp(0.0, startMeters, endMeters);
        const float minimumRayAltitudeMeters =
            max(0.0, sqrt(impactDistanceSquared + lowestRayMeters * lowestRayMeters) - planetRadiusMeters);
        const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
        const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
        const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
        const float3 physicalMieAndAbsorption =
            max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0)) +
            max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
        const float fogExtinctionPerMeter =
            enableLocalGroundFog ? max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0) : 0.0;
        const float fogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
        const float3 peakExtinctionPerMeter =
            physicalRayleigh * (exp(-minimumRayAltitudeMeters / safeScaleHeightMeters) / safeScaleHeightMeters) +
            physicalMieAndAbsorption *
                (exp(-minimumRayAltitudeMeters / (safeScaleHeightMeters * mieScaleHeightRatio)) /
                 (safeScaleHeightMeters * mieScaleHeightRatio)) +
            float3(fogExtinctionPerMeter * exp(-minimumRayAltitudeMeters / fogScaleHeightMeters));
        const float estimatedMaximumOpticalDepth =
            max(peakExtinctionPerMeter.x, max(peakExtinctionPerMeter.y, peakExtinctionPerMeter.z)) *
            segmentLengthMeters;
        const int distanceSamples = int(ceil(segmentLengthMeters / 12000.0));
        const int opticalDepthSamples = int(ceil(estimatedMaximumOpticalDepth * 0.75));
        const int eclipseFloorSamples = (enableLunarEclipse && segmentLengthMeters > 4000.0) ? 8 : 0;
        const int minimumSurfaceSamples =
            (segmentLengthMeters < 150.0 && estimatedMaximumOpticalDepth < 0.05) ? 2 : 4;
        const int maximumSurfaceSamples = max(baseSampleCount, estimatedMaximumOpticalDepth > 8.0 ? 16 : 8);
        sampleCount = clamp(
            max(max(minimumSurfaceSamples, eclipseFloorSamples), max(distanceSamples, opticalDepthSamples)),
            minimumSurfaceSamples, maximumSurfaceSamples
        );
    }

    const float cloudSplitRayMeters = cloudHitDistanceMeters >= 0.0
        ? clamp(observerProjectionMeters + cloudHitDistanceMeters, startMeters, endMeters)
        : -1.0e30;
    const float nearHighCloudSplitRayMeters = nearHighCloudHitDistanceMeters >= 0.0
        ? clamp(observerProjectionMeters + nearHighCloudHitDistanceMeters, startMeters, endMeters)
        : -1.0e30;
    const float farHighCloudSplitRayMeters = farHighCloudHitDistanceMeters >= 0.0
        ? clamp(observerProjectionMeters + farHighCloudHitDistanceMeters, startMeters, endMeters)
        : -1.0e30;

    // Split rays straddling closest approach (s = 0.0) at flight altitudes >= 750 m into contiguous descending
    // [start, 0] and ascending [0, end] half-chords inside a single loop (zero shader-inlining register bloat) so
    // near-side quadrature nodes stay identical across the planet limb (zero resolution halving at tangAlt == 0.0),
    // while keeping near-ground (< 750 m) single-segment quadrature intact for 64 bar Hadean pitch == 0 monotonicity.
    const bool splitAtClosestApproach =
        (observerAltitudeMeters >= 750.0) && (startMeters < 0.0) && (endMeters > 0.0);
    const int halfCount = splitAtClosestApproach ? 2 : 1;
    float3 totalRadiance = float3(0.0, 0.0, 0.0);
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    for (int halfIndex = 0; halfIndex < halfCount; ++halfIndex) {
        const float halfSegmentStartMeters = (splitAtClosestApproach && halfIndex == 1) ? 0.0 : startMeters;
        const float halfSegmentEndMeters = (splitAtClosestApproach && halfIndex == 0) ? 0.0 : endMeters;
        const bool includeCloud = (cloudHitDistanceMeters >= 0.0) &&
            (!splitAtClosestApproach || (halfIndex == 0 ? (cloudSplitRayMeters <= 0.0) : (cloudSplitRayMeters > 0.0)));
        const bool includeNearCirrus = (nearHighCloudHitDistanceMeters >= 0.0) &&
            (!splitAtClosestApproach ||
             (halfIndex == 0 ? (nearHighCloudSplitRayMeters <= 0.0) : (nearHighCloudSplitRayMeters > 0.0)));
        const bool includeFarCirrus = (farHighCloudHitDistanceMeters >= 0.0) &&
            (!splitAtClosestApproach ||
             (halfIndex == 0 ? (farHighCloudSplitRayMeters <= 0.0) : (farHighCloudSplitRayMeters > 0.0)));
        float3 halfSegmentTransmittance = float3(1.0, 1.0, 1.0);
        const float3 halfSegmentRadiance = evaluateAtmosphericShellSegment(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, closestPointMeters, impactDistanceSquared,
            halfSegmentStartMeters, halfSegmentEndMeters, planetRadiusMeters, safeScaleHeightMeters,
            spacingScaleMeters, solarAngularRadiusRadians, optics, sampleCount, halfSegmentTransmittance,
            eclipseGeometry, enableLunarEclipse, enableLocalGroundFog,
            includeCloud ? cloudRadiance : float3(0.0, 0.0, 0.0),
            includeCloud ? cloudTransmittance : 1.0,
            includeCloud ? cloudSplitRayMeters : -1.0e30,
            includeNearCirrus ? nearHighCloudRadiance : float3(0.0, 0.0, 0.0),
            includeNearCirrus ? nearHighCloudTransmittance : 1.0,
            includeNearCirrus ? nearHighCloudSplitRayMeters : -1.0e30,
            includeFarCirrus ? farHighCloudRadiance : float3(0.0, 0.0, 0.0),
            includeFarCirrus ? farHighCloudTransmittance : 1.0,
            includeFarCirrus ? farHighCloudSplitRayMeters : -1.0e30
        );
        totalRadiance += totalTransmittance * halfSegmentRadiance;
        totalTransmittance *= halfSegmentTransmittance;
        if (max(totalTransmittance.x, max(totalTransmittance.y, totalTransmittance.z)) < 1.0e-7) {
            break;
        }
    }
    viewTransmittance = totalTransmittance;
    return totalRadiance;
}
