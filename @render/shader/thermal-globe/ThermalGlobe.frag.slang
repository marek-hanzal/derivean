// Cohesive orbital globe, 2:1 flat map, and space-sky fragment entry point (451 lines): unifies natural
// Lambertian + Planck blackbody radiance, atmospheric shell, linear-HDR output, smooth barycentric hillshaded
// elevation diagnostic rendering, and crisp non-interpolated cyclic diagnostic overlays.
#include "globe-axis/GlobeAxis.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"
#include "thermal-globe/ThermalGlobeVectorOverlay.slang"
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
    const float3 matteAlbedo = max(visual0.xyz * weights.x + visual1.xyz * weights.y + visual2.xyz * weights.z, float3(0.0));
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
float3 evaluateDiagnosticSurfaceColor(float3 geometricNormal, ThermalGlobeRegionSample regionSample,
                                      float2 pixelPosition) {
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
    return encodeLinearToDitheredSrgb(decodeSrgbToLinear(saturate(nearestVisual.colorAndScalar.xyz)) * hillshadeFactor,
                                      pixelPosition);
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
    const float3 sunDirection = uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w > 0.0 ?
        normalize(uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - geometricNormal) :
        uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    // Spherical horizon mask prevents elevated slopes on the night side from catching sunlight past sunset.
    const float horizonMask = smoothstep(-0.04, 0.06, dot(geometricNormal, sunDirection));
    // Strictly matte Lambertian diffuse solar illumination + analytic eclipse shadow (zero Phong specular!).
    float sunlight = horizonMask * saturate(dot(shadingNormal, sunDirection)) *
        uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
    float eclipseVisibility = 1.0;
    if (uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5 && dot(geometricNormal, sunDirection) > -0.14) {
        eclipseVisibility = horizonMask > 0.0
            ? evaluatePlanetSolarVisibility(geometricNormal, geometricNormal, uniforms.spaceSky.eclipseGeometry)
            : evaluateVisibleSolarDiscFraction(
                  uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - geometricNormal,
                  uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w,
                  uniforms.spaceSky.eclipseGeometry.moonCenterAndRadius.xyz - geometricNormal,
                  uniforms.spaceSky.eclipseGeometry.moonCenterAndRadius.w);
        sunlight *= eclipseVisibility;
    }
    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    if (atmospherePressureScale > 0.0) {
        const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
        const float safeScaleHeightMeters = max(uniforms.atmosphericShellParameters.y, 1.0);
        const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
        const float multiScatterWeight = saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w);
        const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
        const float mieAsymmetry = clamp(uniforms.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
        const float3 physicalRayleigh = max(uniforms.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0));
        const float3 physicalMie = max(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0));
        const float3 physicalMieAndAbsorption =
            physicalMie + max(uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0));
        const float groundFogExtinctionPerMeter =
            max(uniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
        const float groundFogScaleHeightMeters =
            max(uniforms.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
        const float groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;
        // horizonMask already attenuates the setting solar disc across the spherical limb.
        const float3 surfaceSolarTransmittance = atmosphericShellSunTransmittance(
            geometricNormal * planetRadiusMeters,
            planetRadiusMeters * planetRadiusMeters,
            1.0,
            1.0,
            sunDirection,
            asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)),
            planetRadiusMeters,
            atmosphereRadiusMeters,
            safeScaleHeightMeters,
            mieScaleHeightRatio,
            physicalRayleigh,
            physicalMieAndAbsorption,
            false,
            groundFogExtinctionPerMeter,
            groundFogScaleHeightMeters
        );
        const float cloudShadowMultiplier = applyOrbitalCloudShadow
            ? evaluateOrbitalGlobeCloudShadow(geometricNormal, sunDirection, planetRadiusMeters, uniforms.atmosphericOptics)
            : 1.0;
        const float solarZenithCosine = clamp(dot(geometricNormal, sunDirection), -1.0, 1.0);
        const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * eclipseVisibility;
        const float3 surfaceTransportAbove =
            physicalRayleigh + physicalMie * (1.0 - mieAsymmetry) +
            float3(groundFogVerticalOpticalDepth * (1.0 - mieAsymmetry));
        const float3 topDownPenetration =
            evaluateAtmosphericTopDownPenetration(surfaceTransportAbove, multiScatterWeight, max(solarZenithCosine, 0.0));
        const float3 denseTwilightWarmth = lerp(
            float3(1.0, 1.0, 1.0),
            lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, solarZenithCosine)),
            multiScatterWeight
        );
        const float3 diffuseSkyIrradiance =
            uniforms.atmosphericOptics.multiScatterTintAndSurfaceSunTransmittance.xyz *
            denseTwilightWarmth * topDownPenetration *
            (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w * solarElevationFactor *
             uniforms.spaceSky.sunDirectionAndIrradianceScale.w);
        const float3 thermalSkyDomeAmbient =
            max(uniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0)) *
            (0.18 * multiScatterWeight);
        return float3(nightAmbient) +
            referenceSolarIrradianceOverPi * sunlight * cloudShadowMultiplier * surfaceSolarTransmittance +
            diffuseSkyIrradiance + thermalSkyDomeAmbient;
    }
    return float3(nightAmbient + referenceSolarIrradianceOverPi * sunlight);
}

[shader("fragment")]
float4 fragmentMain(ThermalGlobeVertexOutput input) : SV_Target {
    const float exposure =
        uniforms.atmosphericShellParameters.w > 0.0 ? uniforms.atmosphericShellParameters.w : 0.94;
    const float2 pixelSize = max(fwidth(input.clipCoordinates), float2(0.00001));
    const bool regionalMap = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.x > 0.5;
    const bool diagnosticMap = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.y > 0.5;
    const bool showGrid = regionalMap && uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.z > 0.5;
    const bool showVectorOverlay = regionalMap && uniforms.regionalGridCountsAndFlags.z != 0u;
    const bool showEdgeOverlay = regionalMap && uniforms.regionalGridCountsAndFlags.w != 0u;
    const bool sampleRegionalDerivatives = showGrid || showVectorOverlay || showEdgeOverlay;

    // 2:1 Equirectangular Flat Map Mode (Tab).
    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float2 normalizedCoordinates = input.clipCoordinates / uniforms.mapScaleAndVisibility.xy;
        const float2 degreesAtPixel =
            normalizedCoordinates * float2(180.0, 90.0) + degrees(uniforms.temperatureEmissivityAndMapCenter.zw);
        const float2 clampedDegreesAtPixel = float2(degreesAtPixel.x, clamp(degreesAtPixel.y, -90.0, 90.0));
        const float3 direction = directionFromThermalMapCoordinates(clampedDegreesAtPixel);
        const float3 rightDirectionStep = sampleRegionalDerivatives ? ddx(direction) : float3(0.0);
        const float3 downDirectionStep = sampleRegionalDerivatives ? ddy(direction) : float3(0.0);
        const float2 graticuleDistance = abs(frac(degreesAtPixel / 30.0 + 0.5) - 0.5) * 30.0;
        const float2 graticuleWidth = fwidth(degreesAtPixel);
        const bool insideMap = abs(normalizedCoordinates.x) <= 1.00001 && abs(degreesAtPixel.y) <= 90.001;
        const float2 lineWeight = 1.0 - smoothstep(float2(0.0), graticuleWidth, graticuleDistance);
        float3 displayColor = float3(0.015, 0.014, 0.022);
        if (insideMap) {
            const ThermalGlobeRegionSample sample = regionalMap ? sampleThermalGlobeRegion(direction) : (ThermalGlobeRegionSample)0;
            const uint region = sample.nearestCell;
            if (diagnosticMap) {
                displayColor =
                    regionalMap ? evaluateDiagnosticSurfaceColor(direction, sample, input.clipPosition.xy) : float3(0.0);
            } else {
                const float3 shadingNormal = regionalMap ? evaluateHillshadedSurfaceNormal(direction, sample) : direction;
                const float3 reflectedIrradiance = evaluateSolarReflectedIrradiance(direction, shadingNormal, false);
                const float3 radiance = regionalMap
                    ? evaluateNaturalSurfaceRadiance(sample, reflectedIrradiance)
                    : (input.previewEmissionRadiance + float3(0.32, 0.34, 0.38) * reflectedIrradiance);
                const float3 linearColor = applyAgxToneMapping(radiance, exposure);
                const float graticule = max(lineWeight.x, lineWeight.y) * 0.12;
                displayColor = encodeLinearToDitheredSrgb(
                    lerp(linearColor, float3(0.42, 0.54, 0.68), graticule), input.clipPosition.xy);
            }
            if (showGrid || showEdgeOverlay) {
                const ThermalGlobeEdgeSample edgeSample = evaluateThermalGlobeEdges(
                    region, direction, rightDirectionStep, downDirectionStep, showGrid, showEdgeOverlay);
                if (showGrid) {
                    displayColor = drawThermalGlobeGrid(displayColor, edgeSample.gridDistancePixels, 1.0);
                }
                if (showEdgeOverlay) {
                    displayColor = drawThermalGlobeEdgeOverlay(displayColor, edgeSample, 1.0);
                }
            }
            if (showVectorOverlay) {
                displayColor = drawThermalGlobeVectorOverlay(
                    displayColor, region, direction, rightDirectionStep, downDirectionStep, 1.0);
            }
        }
        return float4(drawFlatSurfaceLocationArrow(displayColor, input.clipCoordinates, pixelSize, uniforms.flatMarkerLocationAndHeading), 1.0);
    }

    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 cameraPosition = uniforms.cameraPositionAndRadius.xyz;
    const float radius = uniforms.cameraPositionAndRadius.w;
    const float3 ray = normalize(input.worldRay);
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(input.worldRay);
    const MoonDiscSample moon = evaluateMoonDisc(ray, pixelAngle, uniforms.spaceSky);

    const bool outputLinearHdr = uniforms.outputModeAndPadding.x != 0u && !diagnosticMap;

    // Pure Space Sky background when no planet is active (welcome/setup screen).
    if (radius <= 0.0) {
        const float3 skyRadiance = compositeSpaceSky(input.worldRay, rightRayStep, downRayStep, pixelAngle, moon, uniforms.spaceSky);
        if (outputLinearHdr) {
            return float4(min(max(skyRadiance * exposure, float3(0.0)), float3(65000.0)), 1.0);
        }
        return float4(encodeLinearToDitheredSrgb(applyAgxToneMapping(skyRadiance, exposure), input.clipPosition.xy), 1.0);
    }

    const float projectedDistance = dot(-cameraPosition, ray);
    const float distanceSquared = dot(cameraPosition, cameraPosition) - projectedDistance * projectedDistance;
    const float signedDistanceSquared = radius * radius - distanceSquared;
    const float halfPixelDistanceSquared = max(0.5 * fwidth(signedDistanceSquared), 1.0e-6);
    const float planetCoverage = projectedDistance > 0.0 ?
        smoothstep(-halfPixelDistanceSquared, halfPixelDistanceSquared, signedDistanceSquared) : 0.0;

    const float distanceToSurface = projectedDistance - sqrt(max(signedDistanceSquared, 0.0));
    const float3 normal = normalize(cameraPosition + ray * distanceToSurface);
    const float metersPerUnit = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
    const bool foregroundMoon = planetCoverage > 0.0 && moon.nearDistanceMeters > 0.0 &&
        moon.nearDistanceMeters < distanceToSurface * metersPerUnit;
    const bool sampleSurfaceDirections = sampleRegionalDerivatives || uniforms.globeMarkerNormalAndDepth.w > 0.0;
    const float3 rightDirectionStep = sampleSurfaceDirections ? ddx(normal) : float3(0.0);
    const float3 downDirectionStep = sampleSurfaceDirections ? ddy(normal) : float3(0.0);

    // Physical atmospheric shell (Bruneton & Neyret 2008) — strictly 0.0 when surfacePressureScale == 0.0.
    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    float3 atmosphereTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphereInscatter = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale > 0.0 && !diagnosticMap && uniforms.mapScaleAndVisibility.w > 0.5) {
        const float3 sunDirection = uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
        const float solarLuminosity = uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
        const float visibleSurfaceMeters = planetCoverage > 0.5 ? (distanceToSurface * metersPerUnit) : -1.0;
        atmosphereInscatter = evaluateAtmosphericShellRadiance(
            ray, sunDirection, solarLuminosity, cameraPosition * metersPerUnit,
            uniforms.atmosphericShellParameters.z, uniforms.atmosphericShellParameters.y,
            atmospherePressureScale, asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)),
            uniforms.atmosphericOptics, atmosphereTransmittance, visibleSurfaceMeters,
            // Intentional orbital quadrature trade-off: enableLocalGroundFog = false avoids shallow-fog undersampling.
            uniforms.spaceSky.eclipseGeometry, uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5, false);
    }

    const float3 observerUpDirection = length(cameraPosition) > 0.0 ? normalize(cameraPosition) : float3(0.0);
    const float sunHeightAboveLimbRadians = evaluateSunHeightAbovePlanetLimbRadians(
        cameraPosition, radius, uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz);
    const float3 sunDirection = uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    float3 foregroundSolarVeil = float3(0.0);
    if (!diagnosticMap && planetCoverage > 0.0 && uniforms.spaceSky.solarDiscAndEclipseModes.x > 0.0 &&
        uniforms.spaceSky.sunDirectionAndIrradianceScale.w > 0.0 && dot(ray, sunDirection) > 0.96) {
        const DisplayedSolarVisibility limbVisibility = evaluateDisplayedSolarVisibility(
            uniforms.spaceSky, sunHeightAboveLimbRadians, observerUpDirection);
        foregroundSolarVeil = evaluateSolarOpticalGlare(ray, 1.0, uniforms.spaceSky, limbVisibility);
    }

    float3 globeColor = float3(0.0);
    uint locatedRegion = 0u;
    ThermalGlobeEdgeSample edgeSample;
    edgeSample.gridDistancePixels = 1.0e6;
    edgeSample.overlayColor = float3(0.0);
    edgeSample.overlayCoverage = 0.0;
    if (planetCoverage > 0.0) {
        const ThermalGlobeRegionSample sample = regionalMap ? sampleThermalGlobeRegion(normal) : (ThermalGlobeRegionSample)0;
        locatedRegion = sample.nearestCell;
        if (showGrid || showEdgeOverlay) {
            edgeSample = evaluateThermalGlobeEdges(
                locatedRegion, normal, rightDirectionStep, downDirectionStep, showGrid, showEdgeOverlay);
        }
        if (diagnosticMap) {
            globeColor =
                regionalMap ? evaluateDiagnosticSurfaceColor(normal, sample, input.clipPosition.xy) : float3(0.0);
        } else {
            const float3 shadingNormal = regionalMap ? evaluateHillshadedSurfaceNormal(normal, sample) : normal;
            const bool applyOrbitalClouds =
                atmospherePressureScale > 0.0 && uniforms.mapScaleAndVisibility.w > 0.5 &&
                uniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z > 1.0e-4;
            const float3 reflectedIrradiance =
                evaluateSolarReflectedIrradiance(normal, shadingNormal, applyOrbitalClouds);
            float3 surfaceRadiance = regionalMap
                ? evaluateNaturalSurfaceRadiance(sample, reflectedIrradiance)
                : (input.previewEmissionRadiance + float3(0.32, 0.34, 0.38) * reflectedIrradiance);
            float3 planetRadiance = surfaceRadiance * atmosphereTransmittance + atmosphereInscatter + foregroundSolarVeil;
            if (applyOrbitalClouds) {
                float cloudEclipseVisibility = 1.0;
                if (uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5 && dot(normal, sunDirection) > -0.14) {
                    cloudEclipseVisibility = evaluateVisibleSolarDiscFraction(
                        uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - normal,
                        uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w,
                        uniforms.spaceSky.eclipseGeometry.moonCenterAndRadius.xyz - normal,
                        uniforms.spaceSky.eclipseGeometry.moonCenterAndRadius.w);
                }
                const OrbitalCloudDeckSample orbitalClouds = evaluateOrbitalGlobeCloudDeck(
                    normal, sunDirection, uniforms.spaceSky.sunDirectionAndIrradianceScale.w, cloudEclipseVisibility,
                    uniforms.atmosphericShellParameters.z, uniforms.atmosphericShellParameters.y,
                    asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)), uniforms.atmosphericOptics
                );
                if (orbitalClouds.opacity > 0.0) {
                    const float cloudTopAltitudeMeters =
                        uniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.x +
                        0.65 * uniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.y;
                    const float safeScaleHeightMeters = max(uniforms.atmosphericShellParameters.y, 1.0);
                    const float planetRadiusMeters = max(uniforms.atmosphericShellParameters.z, 1.0);
                    const float multiScatterWeight =
                        saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w);
                    const float mieScaleHeightMeters =
                        safeScaleHeightMeters * atmosphericMieScaleHeightRatio(multiScatterWeight);
                    const float aboveCloudRayleighFraction = exp(-cloudTopAltitudeMeters / safeScaleHeightMeters);
                    const float aboveCloudMieFraction = exp(-cloudTopAltitudeMeters / mieScaleHeightMeters);
                    const float viewZenithCosine = max(dot(normal, -ray), 0.0);
                    const float rayleighChapmanAirmass = rsqrt(
                        viewZenithCosine * viewZenithCosine +
                        (2.0 * safeScaleHeightMeters) / (atmosphericPi * planetRadiusMeters));
                    const float mieChapmanAirmass = rsqrt(
                        viewZenithCosine * viewZenithCosine +
                        (2.0 * mieScaleHeightMeters) / (atmosphericPi * planetRadiusMeters));
                    const float3 physicalRayleigh =
                        max(uniforms.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0));
                    const float3 physicalMieAndAbsorption =
                        max(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0)) +
                        max(uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0));
                    const float3 estimatedRayleighOpticalDepth = physicalRayleigh * rayleighChapmanAirmass;
                    const float3 estimatedMieOpticalDepth = physicalMieAndAbsorption * mieChapmanAirmass;
                    const float3 estimatedTotalOpticalDepth =
                        max(estimatedRayleighOpticalDepth + estimatedMieOpticalDepth, float3(1.0e-12, 1.0e-12, 1.0e-12));
                    const float3 aboveCloudOpticalFraction =
                        (estimatedRayleighOpticalDepth * aboveCloudRayleighFraction +
                         estimatedMieOpticalDepth * aboveCloudMieFraction) / estimatedTotalOpticalDepth;
                    const float3 opticalDepthAboveCloudAnalytic =
                        estimatedRayleighOpticalDepth * aboveCloudRayleighFraction +
                        estimatedMieOpticalDepth * aboveCloudMieFraction;
                    const float3 opticalDepthAboveCloudRaymarched =
                        -log(max(atmosphereTransmittance, float3(1.0e-12, 1.0e-12, 1.0e-12))) *
                        aboveCloudOpticalFraction;
                    const float3 raymarchTrustWeight = smoothstep(
                        float3(1.0e-10, 1.0e-10, 1.0e-10), float3(1.0e-6, 1.0e-6, 1.0e-6), atmosphereTransmittance);
                    const float3 opticalDepthAboveCloud =
                        lerp(opticalDepthAboveCloudAnalytic, opticalDepthAboveCloudRaymarched, raymarchTrustWeight);
                    const float3 transmittanceAboveCloud = exp(-opticalDepthAboveCloud);
                    // Radiative-transfer inscatter partitioning: (1 - exp(-tau_above)) / (1 - exp(-tau_total)) ensures
                    // opaque clouds on optically thick atmospheres only mask inscatter originating BELOW cloud top.
                    const float3 totalScatterOpacity = float3(1.0, 1.0, 1.0) - atmosphereTransmittance;
                    const float3 aboveCloudScatterOpacity = float3(1.0, 1.0, 1.0) - transmittanceAboveCloud;
                    const float3 inscatterAboveCloudFraction = float3(
                        totalScatterOpacity.x > 1.0e-4 ? saturate(aboveCloudScatterOpacity.x / totalScatterOpacity.x)
                                                       : aboveCloudOpticalFraction.x,
                        totalScatterOpacity.y > 1.0e-4 ? saturate(aboveCloudScatterOpacity.y / totalScatterOpacity.y)
                                                       : aboveCloudOpticalFraction.y,
                        totalScatterOpacity.z > 1.0e-4 ? saturate(aboveCloudScatterOpacity.z / totalScatterOpacity.z)
                                                       : aboveCloudOpticalFraction.z
                    );
                    const float3 visibleAtmosphereInscatter =
                        atmosphereInscatter *
                        (float3(1.0, 1.0, 1.0) -
                         orbitalClouds.opacity * (float3(1.0, 1.0, 1.0) - inscatterAboveCloudFraction));
                    planetRadiance =
                        surfaceRadiance * (atmosphereTransmittance * (1.0 - orbitalClouds.opacity)) +
                        orbitalClouds.radiance * (transmittanceAboveCloud * orbitalClouds.opacity) +
                        visibleAtmosphereInscatter + foregroundSolarVeil;
                }
            }
            globeColor = outputLinearHdr ? (planetRadiance * exposure) : applyAgxToneMapping(planetRadiance, exposure);
        }
    }

    const float3 foregroundMoonColor = foregroundMoon
        ? (outputLinearHdr ? ((moon.radiance + foregroundSolarVeil) * exposure)
                           : applyAgxToneMapping(moon.radiance + foregroundSolarVeil, exposure))
        : float3(0.0);
    const float3 globeLinear = diagnosticMap ? decodeSrgbToLinear(globeColor) : globeColor;
    const float3 foregroundLinear = foregroundMoon ? lerp(globeLinear, foregroundMoonColor, moon.coverage) : globeLinear;
    if (outputLinearHdr) {
        float3 sceneRadiance = foregroundLinear;
        if (planetCoverage < 1.0) {
            const float3 skyRadiance = compositeSpaceSky(input.worldRay, rightRayStep, downRayStep, pixelAngle, moon,
                uniforms.spaceSky, sunHeightAboveLimbRadians, observerUpDirection);
            const float3 limbRadiance = (skyRadiance * atmosphereTransmittance + atmosphereInscatter) * exposure;
            sceneRadiance = lerp(limbRadiance, foregroundLinear, planetCoverage);
        }
        float3 overlayZero = regionalMap ? drawGlobeAxis(float3(0.0), input.clipCoordinates, pixelSize,
            uniforms.projectedNorthAxis, uniforms.projectedSouthAxis, planetCoverage, cameraPosition.y, radius) : float3(0.0);
        float3 overlayOne = regionalMap ? drawGlobeAxis(float3(1.0), input.clipCoordinates, pixelSize,
            uniforms.projectedNorthAxis, uniforms.projectedSouthAxis, planetCoverage, cameraPosition.y, radius) : float3(1.0);
        overlayZero = drawGlobeSurfaceLocationArrow(overlayZero, normal, rightDirectionStep, downDirectionStep,
            pixelSize.y, planetCoverage, uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale);
        overlayOne = drawGlobeSurfaceLocationArrow(overlayOne, normal, rightDirectionStep, downDirectionStep,
            pixelSize.y, planetCoverage, uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale);
        const float3 overlayTransmittance = saturate(overlayOne - overlayZero);
        if (any(overlayTransmittance < float3(0.9999))) {
            sceneRadiance = sceneRadiance * overlayTransmittance + decodeSrgbToLinear(saturate(overlayZero)) * 0.90;
        }
        return float4(min(max(sceneRadiance, float3(0.0)), float3(65000.0)), 1.0);
    }
    float3 shadedColor;
    if (planetCoverage >= 1.0) {
        shadedColor = (!foregroundMoon && diagnosticMap)
            ? globeColor
            : encodeLinearToDitheredSrgb(foregroundLinear, input.clipPosition.xy);
    } else {
        const float3 skyRadiance = compositeSpaceSky(input.worldRay, rightRayStep, downRayStep, pixelAngle, moon,
            uniforms.spaceSky, sunHeightAboveLimbRadians, observerUpDirection);
        const float3 limbRadiance = skyRadiance * atmosphereTransmittance + atmosphereInscatter;
        const float3 skyColor = applyAgxToneMapping(limbRadiance, exposure);
        shadedColor = encodeLinearToDitheredSrgb(lerp(skyColor, foregroundLinear, planetCoverage), input.clipPosition.xy);
    }

    const float surfaceOverlayCoverage = foregroundMoon ? planetCoverage * (1.0 - moon.coverage) : planetCoverage;
    float3 overlaidColor = showGrid ? drawThermalGlobeGrid(shadedColor, edgeSample.gridDistancePixels, surfaceOverlayCoverage) : shadedColor;
    if (showEdgeOverlay && surfaceOverlayCoverage > 0.0) {
        overlaidColor = drawThermalGlobeEdgeOverlay(overlaidColor, edgeSample, surfaceOverlayCoverage);
    }
    if (showVectorOverlay && surfaceOverlayCoverage > 0.0) {
        overlaidColor = drawThermalGlobeVectorOverlay(
            overlaidColor, locatedRegion, normal, rightDirectionStep, downDirectionStep, surfaceOverlayCoverage);
    }
    const float3 displayColor = regionalMap ? drawGlobeAxis(overlaidColor, input.clipCoordinates, pixelSize,
        uniforms.projectedNorthAxis, uniforms.projectedSouthAxis, planetCoverage, cameraPosition.y, radius) : overlaidColor;
    return float4(drawGlobeSurfaceLocationArrow(displayColor, normal, rightDirectionStep, downDirectionStep,
        pixelSize.y, planetCoverage, uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale), 1.0);
}
