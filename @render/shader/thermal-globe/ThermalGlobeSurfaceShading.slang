// Orbital and flat-map natural surface shading, matte Horn hillshading, discrete Voronoi diagnostic surface
// coloring, atmospheric solar irradiance, and orbital cloud-deck compositing for ThermalGlobe.
// References: Horn (1981); Bruneton & Neyret (2008) (docs/credits.md).
#pragma once

#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/PhysicalBlackbodyCommon.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

// Evaluates smooth barycentric matte albedo and Planck blackbody emission across the Voronoi dual triangle.
// Strictly diffuse Lambertian reflectance (zero plastic specular highlights) + 16-bin Planck blackbody glow.
float3 evaluateNaturalSurfaceRadiance(ThermalGlobeRegionSample regionSample, float3 reflectedIrradiance) {
    const float4 visual0 = loadGlobeCellVisual(regionSample.triangleVertices.x).colorAndScalar;
    const float4 visual1 = loadGlobeCellVisual(regionSample.triangleVertices.y).colorAndScalar;
    const float4 visual2 = loadGlobeCellVisual(regionSample.triangleVertices.z).colorAndScalar;
    const float3 weights = regionSample.barycentricWeights;
    const float3 matteAlbedo =
        max(visual0.xyz * weights.x + visual1.xyz * weights.y + visual2.xyz * weights.z, float3(0.0));
    const float temperatureKelvin = visual0.w * weights.x + visual1.w * weights.y + visual2.w * weights.z;
    const float3 blackbodyEmission =
        computePhysicalBlackbodyLinearColor(temperatureKelvin) * uniforms.temperatureEmissivityAndMapCenter.y;
    return matteAlbedo * reflectedIrradiance + blackbodyEmission;
}

// Smoothly reconstructs the strictly matte topographic hillshading normal from authoritative Voronoi
// elevation gradients (Horn 1981, see docs/credits.md). Zero relief yields the exact spherical normal.
float3 evaluateHillshadedSurfaceNormal(float3 geometricNormal, ThermalGlobeRegionSample regionSample) {
    const float3 gradient0 = loadGlobeCellVisual(regionSample.triangleVertices.x).surfaceElevationGradientAndMeters.xyz;
    const float3 gradient1 = loadGlobeCellVisual(regionSample.triangleVertices.y).surfaceElevationGradientAndMeters.xyz;
    const float3 gradient2 = loadGlobeCellVisual(regionSample.triangleVertices.z).surfaceElevationGradientAndMeters.xyz;
    const float3 weights = regionSample.barycentricWeights;
    const float3 interpolatedGradient = gradient0 * weights.x + gradient1 * weights.y + gradient2 * weights.z;
    const float3 tangentGradient = interpolatedGradient - geometricNormal * dot(interpolatedGradient, geometricNormal);
    return normalize(geometricNormal - tangentGradient);
}

float3 evaluateObliqueInspectionLightDirection(float3 geometricNormal) {
    const float3 referenceAxis = abs(geometricNormal.y) < 0.92 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
    const float3 tangentEast = normalize(cross(referenceAxis, geometricNormal));
    const float3 tangentNorth = cross(geometricNormal, tangentEast);
    return normalize(geometricNormal * 0.86 - tangentEast * 0.36 + tangentNorth * 0.36);
}

// Evaluates diagnostic map color: renders crisp discrete per-Voronoi-cell colors across all diagnostic layers
// (zero blurry triangle interpolation), adding subtle per-cell oblique Lambertian topographic relief shading on
// Elevation (flagged via uniforms.outputModeAndPadding.y) so every Voronoi column reads with exact crisp boundaries.
float3 evaluateDiagnosticSurfaceColor(
    float3 geometricNormal, ThermalGlobeRegionSample regionSample, float2 pixelPosition
) {
    const GlobeCellVisualRecord nearestVisual = loadGlobeCellVisual(regionSample.nearestCell);
    const bool isElevationLayer = uniforms.outputModeAndPadding.y != 0u;
    if (!isElevationLayer) {
        return nearestVisual.colorAndScalar.xyz;
    }
    const float3 cellGradient = nearestVisual.surfaceElevationGradientAndMeters.xyz;
    const float3 tangentGradient = cellGradient - geometricNormal * dot(cellGradient, geometricNormal);
    const float3 shadingNormal = normalize(geometricNormal - tangentGradient);
    const float3 lightDirection = evaluateObliqueInspectionLightDirection(geometricNormal);
    const float flatReferenceDot = dot(geometricNormal, lightDirection);
    const float hillshadeFactor =
        clamp(1.0 + 0.45 * (dot(shadingNormal, lightDirection) - flatReferenceDot), 0.78, 1.15);
    return encodeLinearToDitheredSrgb(
        decodeSrgbToLinear(saturate(nearestVisual.colorAndScalar.xyz)) * hillshadeFactor, pixelPosition
    );
}

// Evaluates physical Lambertian solar irradiance + analytic lunar eclipse shadow when daylight is enabled,
// or full-planet flat inspection daylight (illuminating both day and night hemispheres with subtle oblique
// relief hillshading) when the player toggles daylight off with [D].
float3 evaluateSolarReflectedIrradiance(float3 geometricNormal, float3 shadingNormal, bool applyOrbitalCloudShadow) {
    const float nightAmbient = 0.018;
    if (uniforms.mapScaleAndVisibility.w <= 0.5) {
        const float3 inspectionLightDirection = evaluateObliqueInspectionLightDirection(geometricNormal);
        return float3(0.14 + 0.88 * saturate(dot(shadingNormal, inspectionLightDirection)));
    }
    const float3 sunDirection = uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w > 0.0
        ? normalize(uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - geometricNormal)
        : uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    // Spherical horizon mask prevents elevated slopes on the night side from catching sunlight past sunset.
    const float horizonMask = smoothstep(-0.04, 0.06, dot(geometricNormal, sunDirection));
    // Strictly matte Lambertian diffuse solar illumination + analytic eclipse shadow (zero Phong specular!).
    float sunlight = horizonMask * saturate(dot(shadingNormal, sunDirection)) *
        uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
    float eclipseVisibility = 1.0;
    if (uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5 && dot(geometricNormal, sunDirection) > -0.14) {
        eclipseVisibility = horizonMask > 0.0
            ? evaluatePlanetSolarVisibility(geometricNormal, geometricNormal, uniforms.spaceSky.eclipseGeometry)
            : evaluateLunarSolarVisibilityAtRadii(geometricNormal, uniforms.spaceSky.eclipseGeometry);
        sunlight *= eclipseVisibility;
    }
    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    if (atmospherePressureScale > 0.0) {
        const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
        const float safeScaleHeightMeters = max(uniforms.atmosphericShellParameters.y, 1.0);
        const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
        const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(uniforms.atmosphericOptics);
        // horizonMask already attenuates the setting solar disc across the spherical limb.
        const float3 surfaceSolarTransmittance = atmosphericShellSunTransmittance(
            geometricNormal * planetRadiusMeters, planetRadiusMeters * planetRadiusMeters, 1.0, 1.0, sunDirection,
            asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)), planetRadiusMeters,
            atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, false,
            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters
        );
        const float cloudShadowMultiplier = applyOrbitalCloudShadow
            ? evaluateOrbitalGlobeCloudShadow(geometricNormal, sunDirection, planetRadiusMeters, uniforms.atmosphericOptics)
            : 1.0;
        const float solarZenithCosine = clamp(dot(geometricNormal, sunDirection), -1.0, 1.0);
        const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * eclipseVisibility;
        const float3 surfaceTransportAbove = evaluateAtmosphericTransportColumn(unpackedOptics, 1.0, 1.0, 1.0);
        const float3 topDownPenetration = evaluateAtmosphericTopDownPenetration(
            surfaceTransportAbove, unpackedOptics.multiScatterWeight, max(solarZenithCosine, 0.0)
        );
        const float3 denseTwilightWarmth =
            evaluateDenseTwilightWarmth(solarZenithCosine, unpackedOptics.multiScatterWeight);
        const float3 diffuseSkyIrradiance =
            unpackedOptics.multiScatterTint * denseTwilightWarmth * topDownPenetration *
            (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w * solarElevationFactor *
             uniforms.spaceSky.sunDirectionAndIrradianceScale.w);
        const float3 thermalSkyDomeAmbient = evaluateThermalSkyDomeAmbient(uniforms.atmosphericOptics);
        return float3(nightAmbient) +
            referenceSolarIrradianceOverPi * sunlight * cloudShadowMultiplier * surfaceSolarTransmittance +
            diffuseSkyIrradiance + thermalSkyDomeAmbient;
    }
    return float3(nightAmbient + referenceSolarIrradianceOverPi * sunlight);
}

float3 evaluateOrbitalPlanetShadedColor(
    ThermalGlobeVertexOutput input, ThermalGlobeRegionSample sample, float3 normal, float3 ray, float3 sunDirection,
    float3 atmosphereTransmittance, float3 atmosphereInscatter, float3 foregroundSolarVeil,
    float atmospherePressureScale, float exposure, bool regionalMap, bool diagnosticMap, bool outputLinearHdr
) {
    if (diagnosticMap) {
        return regionalMap ? evaluateDiagnosticSurfaceColor(normal, sample, input.clipPosition.xy) : float3(0.0);
    }
    const float3 shadingNormal = regionalMap ? evaluateHillshadedSurfaceNormal(normal, sample) : normal;
    const bool applyOrbitalClouds =
        atmospherePressureScale > 0.0 && uniforms.mapScaleAndVisibility.w > 0.5 &&
        uniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z > 1.0e-4;
    const float3 reflectedIrradiance = evaluateSolarReflectedIrradiance(normal, shadingNormal, applyOrbitalClouds);
    const float3 surfaceRadiance = regionalMap
        ? evaluateNaturalSurfaceRadiance(sample, reflectedIrradiance)
        : (input.previewEmissionRadiance + float3(0.32, 0.34, 0.38) * reflectedIrradiance);
    float3 planetRadiance = surfaceRadiance * atmosphereTransmittance + atmosphereInscatter + foregroundSolarVeil;
    if (applyOrbitalClouds) {
        float cloudEclipseVisibility = 1.0;
        if (uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5 && dot(normal, sunDirection) > -0.14) {
            cloudEclipseVisibility = evaluateLunarSolarVisibilityAtRadii(normal, uniforms.spaceSky.eclipseGeometry);
        }
        const OrbitalCloudDeckSample orbitalClouds = evaluateOrbitalGlobeCloudDeck(
            normal, sunDirection, uniforms.spaceSky.sunDirectionAndIrradianceScale.w, cloudEclipseVisibility,
            uniforms.atmosphericShellParameters.z, uniforms.atmosphericShellParameters.y,
            asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)), uniforms.atmosphericOptics
        );
        if (orbitalClouds.opacity > 0.0) {
            planetRadiance = compositeOrbitalCloudsIntoAtmosphere(
                surfaceRadiance, atmosphereTransmittance, atmosphereInscatter, foregroundSolarVeil, orbitalClouds,
                normal, ray, uniforms.atmosphericShellParameters.z, uniforms.atmosphericShellParameters.y,
                uniforms.atmosphericOptics
            );
        }
    }
    return outputLinearHdr ? (planetRadiance * exposure) : applyAgxToneMapping(planetRadiance, exposure);
}
