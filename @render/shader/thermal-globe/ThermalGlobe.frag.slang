// Cohesive orbital globe, 2:1 flat map, and space-sky fragment entry point (304 lines): unifies natural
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

// Evaluates smooth barycentric matte albedo and Planck blackbody emission across the Voronoi dual triangle.
// Strictly diffuse Lambertian reflectance (zero plastic specular highlights) + 16-bin Planck blackbody glow.
float3 evaluateNaturalSurfaceRadiance(ThermalGlobeRegionSample regionSample, float reflectedIrradiance) {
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

// Evaluates diagnostic map color: applies smooth C0 barycentric hypsometric interpolation + subtle Lambertian
// topographic hillshading on Elevation (identified unambiguously by colorAndScalar.w == surfaceElevationMeters
// across the dual triangle), while preserving discrete nearest-cell hues on cyclic azimuth layers (Crustal Motion).
float3 evaluateDiagnosticSurfaceColor(float3 geometricNormal, ThermalGlobeRegionSample regionSample,
                                      float2 pixelPosition) {
    const GlobeCellVisualRecord visual0 = loadGlobeCellVisual(regionSample.triangleVertices.x);
    const GlobeCellVisualRecord visual1 = loadGlobeCellVisual(regionSample.triangleVertices.y);
    const GlobeCellVisualRecord visual2 = loadGlobeCellVisual(regionSample.triangleVertices.z);
    const bool isElevationLayer =
        abs(visual0.colorAndScalar.w - visual0.surfaceElevationGradientAndMeters.w) <= 1.0e-3 &&
        abs(visual1.colorAndScalar.w - visual1.surfaceElevationGradientAndMeters.w) <= 1.0e-3 &&
        abs(visual2.colorAndScalar.w - visual2.surfaceElevationGradientAndMeters.w) <= 1.0e-3;
    if (!isElevationLayer) {
        return loadGlobeCellVisual(regionSample.nearestCell).colorAndScalar.xyz;
    }
    const float3 weights = regionSample.barycentricWeights;
    const float3 linearBaseColor =
        decodeSrgbToLinear(saturate(visual0.colorAndScalar.xyz)) * weights.x +
        decodeSrgbToLinear(saturate(visual1.colorAndScalar.xyz)) * weights.y +
        decodeSrgbToLinear(saturate(visual2.colorAndScalar.xyz)) * weights.z;
    const float3 shadingNormal = evaluateHillshadedSurfaceNormal(geometricNormal, regionSample);
    const float3 lightDirection = evaluateObliqueInspectionLightDirection(geometricNormal);
    const float flatReferenceDot = dot(geometricNormal, lightDirection);
    const float hillshadeFactor =
        clamp(1.0 + 0.52 * (dot(shadingNormal, lightDirection) - flatReferenceDot), 0.72, 1.18);
    return encodeLinearToDitheredSrgb(linearBaseColor * hillshadeFactor, pixelPosition);
}

// Evaluates physical Lambertian solar irradiance + analytic lunar eclipse shadow when daylight is enabled,
// or full-planet flat inspection daylight (illuminating both day and night hemispheres with subtle oblique
// relief hillshading) when the player toggles daylight off with [D].
float evaluateSolarReflectedIrradiance(float3 geometricNormal, float3 shadingNormal) {
    const float nightAmbient = 0.018;
    if (uniforms.mapScaleAndVisibility.w <= 0.5) {
        const float3 inspectionLightDirection = evaluateObliqueInspectionLightDirection(geometricNormal);
        return 0.14 + 0.88 * saturate(dot(shadingNormal, inspectionLightDirection));
    }
    const float3 sunDirection = uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w > 0.0 ?
        normalize(uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - geometricNormal) :
        uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    // Spherical horizon mask prevents elevated slopes on the night side from catching sunlight past sunset.
    const float horizonMask = smoothstep(-0.04, 0.06, dot(geometricNormal, sunDirection));
    // Strictly matte Lambertian diffuse solar illumination + analytic eclipse shadow (zero Phong specular!).
    float sunlight = horizonMask * saturate(dot(shadingNormal, sunDirection)) *
        uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
    if (sunlight > 0.0 && uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5) {
        sunlight *= evaluatePlanetSolarVisibility(geometricNormal, geometricNormal, uniforms.spaceSky.eclipseGeometry);
    }
    return nightAmbient + 1.15 * sunlight;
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
                const float reflectedIrradiance = evaluateSolarReflectedIrradiance(direction, shadingNormal);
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
            atmosphereTransmittance, visibleSurfaceMeters);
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
            const float reflectedIrradiance = evaluateSolarReflectedIrradiance(normal, shadingNormal);
            const float3 surfaceRadiance = regionalMap
                ? evaluateNaturalSurfaceRadiance(sample, reflectedIrradiance)
                : (input.previewEmissionRadiance + float3(0.32, 0.34, 0.38) * reflectedIrradiance);
            const float3 planetRadiance =
                surfaceRadiance * atmosphereTransmittance + atmosphereInscatter + foregroundSolarVeil;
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
