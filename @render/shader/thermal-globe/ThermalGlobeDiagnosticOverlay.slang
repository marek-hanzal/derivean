// Flat 2:1 equirectangular map renderer and linear-HDR / SDR diagnostic overlay compositing for ThermalGlobe.
// Evaluates flat-map coordinates directly in radians for precision at deep zoom (flatZoom up to 1024) and shares
// the unified cubed-sphere LOD tile atlas & Swisstopo contour pipeline with the 3D orbital globe.
#pragma once

#include "globe-axis/GlobeAxis.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/GlobeTileAtlas.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"
#include "thermal-globe/ThermalGlobeSurfaceShading.slang"
#include "thermal-globe/ThermalGlobeVectorOverlay.slang"
#include "world/CameraDisplayTransform.slang"

// Evaluates exact physical Bruneton & Neyret nadir atmospheric transmittance + Rayleigh/Mie inscatter over
// sunlit flat-map terrain and deep ocean so flat-map ocean reflectance matches 3D orbital nadir appearance.
float3 applyFlatMapNadirAtmosphere(float3 surfaceRadiance, float3 surfaceNormalUnit) {
    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    if (atmospherePressureScale <= 0.0 || uniforms.mapScaleAndVisibility.w <= 0.5) {
        return surfaceRadiance;
    }
    const float planetRadiusMeters = max(uniforms.atmosphericShellParameters.z, 1.0);
    const float scaleHeightMeters = max(uniforms.atmosphericShellParameters.y, 1.0);
    const float atmosphereHeightMeters = atmosphereTopInScaleHeights * scaleHeightMeters;
    const float3 sunDirection = uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    const float solarLuminosity = uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
    float3 atmosphereTransmittance = float3(1.0, 1.0, 1.0);
    const float3 atmosphereInscatter = evaluateAtmosphericShellRadiance(
        -surfaceNormalUnit, sunDirection, solarLuminosity,
        surfaceNormalUnit * (planetRadiusMeters + atmosphereHeightMeters), planetRadiusMeters, scaleHeightMeters,
        atmospherePressureScale, asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)),
        uniforms.atmosphericOptics, atmosphereTransmittance, atmosphereHeightMeters,
        uniforms.spaceSky.eclipseGeometry, uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5, false
    );
    return surfaceRadiance * atmosphereTransmittance + atmosphereInscatter;
}

float4 evaluateThermalGlobeFlatMapOutput(
    ThermalGlobeVertexOutput input, float exposure, float2 pixelSize, bool regionalMap, bool diagnosticMap,
    bool showGrid, bool showVectorOverlay, bool showEdgeOverlay, bool sampleRegionalDerivatives
) {
    static const float flatMapPi = 3.14159265359;
    static const float flatMapHalfPi = 1.57079632679;
    static const float graticuleIntervalRadians = flatMapPi / 6.0;

    const float2 normalizedCoordinates = input.clipCoordinates / uniforms.mapScaleAndVisibility.xy;
    const float2 radiansAtPixel =
        normalizedCoordinates * float2(flatMapPi, flatMapHalfPi) + uniforms.temperatureEmissivityAndMapCenter.zw;
    const float clampedLatitudeRadians = clamp(radiansAtPixel.y, -flatMapHalfPi, flatMapHalfPi);
    const float cosineLatitude = cos(clampedLatitudeRadians);
    const float3 direction = float3(
        cosineLatitude * cos(radiansAtPixel.x),
        sin(clampedLatitudeRadians),
        -cosineLatitude * sin(radiansAtPixel.x)
    );

    const bool tileAtlasReady = uniforms.outputModeAndPadding.z != 0u;
    const bool isElevationLayer = diagnosticMap && (uniforms.outputModeAndPadding.y != 0u);
    const bool useTileAtlasShading = regionalMap && tileAtlasReady && (!diagnosticMap || isElevationLayer);
    const bool sampleDirections = sampleRegionalDerivatives || useTileAtlasShading;
    const float3 rightDirectionStep = sampleDirections ? ddx(direction) : float3(0.0);
    const float3 downDirectionStep = sampleDirections ? ddy(direction) : float3(0.0);

    const float2 graticuleDistance =
        abs(frac(radiansAtPixel / graticuleIntervalRadians + 0.5) - 0.5) * graticuleIntervalRadians;
    const float2 graticuleWidth = fwidth(radiansAtPixel);
    const bool insideMap = abs(normalizedCoordinates.x) <= 1.00001 && abs(radiansAtPixel.y) <= flatMapHalfPi + 1.0e-4;
    const float2 lineWeight = 1.0 - smoothstep(float2(0.0), graticuleWidth, graticuleDistance);
    float3 displayColor = float3(0.015, 0.014, 0.022);

    if (insideMap) {
        const bool needVoronoiRegion = regionalMap && (!useTileAtlasShading || showGrid || showVectorOverlay || showEdgeOverlay);
        const ThermalGlobeRegionSample sample =
            needVoronoiRegion ? sampleThermalGlobeRegion(direction) : (ThermalGlobeRegionSample)0;
        const uint region = sample.nearestCell;
        if (useTileAtlasShading) {
            const GlobeTileAtlasSample tileSample =
                sampleGlobeTileAtlas(direction, rightDirectionStep, downDirectionStep, isElevationLayer);
            if (isElevationLayer) {
                displayColor = evaluateTileAtlasElevationColor(
                    direction, tileSample, rightDirectionStep, downDirectionStep, input.clipPosition.xy
                );
            } else {
                const float3 reflectedIrradiance =
                    evaluateSolarReflectedIrradiance(direction, tileSample.hillshadedNormal, false);
                const float3 radiance = applyFlatMapNadirAtmosphere(
                    evaluateTileAtlasNaturalRadiance(
                        tileSample, rightDirectionStep, downDirectionStep, reflectedIrradiance
                    ),
                    direction
                );
                const float3 linearColor = applyAgxToneMapping(radiance, exposure);
                const float graticule = max(lineWeight.x, lineWeight.y) * 0.12;
                displayColor = encodeLinearToDitheredSrgb(
                    lerp(linearColor, float3(0.42, 0.54, 0.68), graticule), input.clipPosition.xy
                );
            }
        } else if (diagnosticMap) {
            displayColor =
                regionalMap ? evaluateDiagnosticSurfaceColor(direction, sample, input.clipPosition.xy) : float3(0.0);
        } else {
            const float3 shadingNormal = regionalMap ? evaluateHillshadedSurfaceNormal(direction, sample) : direction;
            const float3 reflectedIrradiance = evaluateSolarReflectedIrradiance(direction, shadingNormal, false);
            const float3 baseRadiance = regionalMap
                ? evaluateNaturalSurfaceRadiance(sample, reflectedIrradiance)
                : (input.previewEmissionRadiance + float3(0.32, 0.34, 0.38) * reflectedIrradiance);
            const float3 radiance = regionalMap ? applyFlatMapNadirAtmosphere(baseRadiance, direction) : baseRadiance;
            const float3 linearColor = applyAgxToneMapping(radiance, exposure);
            const float graticule = max(lineWeight.x, lineWeight.y) * 0.12;
            displayColor = encodeLinearToDitheredSrgb(
                lerp(linearColor, float3(0.42, 0.54, 0.68), graticule), input.clipPosition.xy
            );
        }
        if (showGrid || showEdgeOverlay) {
            const ThermalGlobeEdgeSample edgeSample = evaluateThermalGlobeEdges(
                region, direction, rightDirectionStep, downDirectionStep, showGrid, showEdgeOverlay
            );
            if (showGrid) {
                displayColor = drawThermalGlobeGrid(displayColor, edgeSample.gridDistancePixels, 1.0);
            }
            if (showEdgeOverlay) {
                displayColor = drawThermalGlobeEdgeOverlay(displayColor, edgeSample, 1.0);
            }
        }
        if (showVectorOverlay) {
            displayColor = drawThermalGlobeVectorOverlay(
                displayColor, region, direction, rightDirectionStep, downDirectionStep, 1.0
            );
        }
    }
    return float4(
        drawFlatSurfaceLocationArrow(displayColor, input.clipCoordinates, pixelSize, uniforms.flatMarkerLocationAndHeading),
        1.0
    );
}

float4 applyThermalGlobeLinearHdrOverlays(
    float3 sceneRadiance, float2 clipCoordinates, float2 pixelSize, float3 normal, float3 rightDirectionStep,
    float3 downDirectionStep, float planetCoverage, float3 cameraPosition, float radius, bool regionalMap
) {
    const float altitudeUnits = max(uniforms.cameraForwardAndAltitudeUnits.w, 0.0);
    float3 overlayZero = regionalMap
        ? drawGlobeAxis(
              float3(0.0), clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
              planetCoverage, cameraPosition.y, radius, altitudeUnits)
        : float3(0.0);
    float3 overlayOne = regionalMap
        ? drawGlobeAxis(
              float3(1.0), clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
              planetCoverage, cameraPosition.y, radius, altitudeUnits)
        : float3(1.0);
    overlayZero = drawGlobeSurfaceLocationArrow(
        overlayZero, normal, rightDirectionStep, downDirectionStep, pixelSize.y, planetCoverage,
        uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale
    );
    overlayOne = drawGlobeSurfaceLocationArrow(
        overlayOne, normal, rightDirectionStep, downDirectionStep, pixelSize.y, planetCoverage,
        uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale
    );
    const float3 overlayTransmittance = saturate(overlayOne - overlayZero);
    float3 outputRadiance = sceneRadiance;
    if (any(overlayTransmittance < float3(0.9999))) {
        outputRadiance = outputRadiance * overlayTransmittance + decodeSrgbToLinear(saturate(overlayZero)) * 0.90;
    }
    return float4(min(max(outputRadiance, float3(0.0)), float3(65000.0)), 1.0);
}

float4 applyThermalGlobeSdrOverlays(
    float3 shadedColor, ThermalGlobeEdgeSample edgeSample, uint locatedRegion, float2 clipCoordinates,
    float2 pixelSize, float3 normal, float3 rightDirectionStep, float3 downDirectionStep, float planetCoverage,
    float surfaceOverlayCoverage, float3 cameraPosition, float radius, bool regionalMap, bool showGrid,
    bool showEdgeOverlay, bool showVectorOverlay
) {
    float3 overlaidColor = showGrid
        ? drawThermalGlobeGrid(shadedColor, edgeSample.gridDistancePixels, surfaceOverlayCoverage)
        : shadedColor;
    if (showEdgeOverlay && surfaceOverlayCoverage > 0.0) {
        overlaidColor = drawThermalGlobeEdgeOverlay(overlaidColor, edgeSample, surfaceOverlayCoverage);
    }
    if (showVectorOverlay && surfaceOverlayCoverage > 0.0) {
        overlaidColor = drawThermalGlobeVectorOverlay(
            overlaidColor, locatedRegion, normal, rightDirectionStep, downDirectionStep, surfaceOverlayCoverage
        );
    }
    const float altitudeUnits = max(uniforms.cameraForwardAndAltitudeUnits.w, 0.0);
    const float3 displayColor = regionalMap
        ? drawGlobeAxis(
              overlaidColor, clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
              planetCoverage, cameraPosition.y, radius, altitudeUnits)
        : overlaidColor;
    return float4(
        drawGlobeSurfaceLocationArrow(
            displayColor, normal, rightDirectionStep, downDirectionStep, pixelSize.y, planetCoverage,
            uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale),
        1.0
    );
}
