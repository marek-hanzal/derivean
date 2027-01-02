// Flat 2:1 equirectangular map renderer and linear-HDR / SDR diagnostic overlay compositing for ThermalGlobe.
// Evaluates flat-map coordinates directly in radians for precision at deep zoom (flatZoom up to 1024) and shares
// the unified cubed-sphere LOD tile atlas & Swisstopo contour pipeline with the 3D orbital globe.
#pragma once

#include "globe-axis/GlobeAxis.slang"
#include "globe-axis/PrimeMeridianOverlay.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/GlobeTileAtlas.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"
#include "thermal-globe/ThermalGlobeSurfaceShading.slang"
#include "thermal-globe/ThermalGlobeVectorOverlay.slang"
#include "world/CameraDisplayTransform.slang"

// Evaluates analytical single-scatter Chandrasekhar/Rayleigh nadir atmospheric column airlight over sunlit liquid
// ocean in 2:1 flat-map mode (zero raymarch loops, matching 3D orbital nadir sapphire ocean without adding backscatter
// haze over dry continental topography or optically thick CO2 test plates).
float3 evaluateFlatMapNadirOceanRayleighAirlight(float3 surfaceNormalUnit, float liquidWaterMask) {
    if (liquidWaterMask <= 0.0 || uniforms.atmosphericShellParameters.x <= 0.0 ||
        uniforms.mapScaleAndVisibility.w <= 0.5) {
        return float3(0.0, 0.0, 0.0);
    }
    const float3 sunDirection = uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    const float solarCosine = clamp(dot(surfaceNormalUnit, sunDirection), -1.0, 1.0);
    const float daylightMask = smoothstep(-0.08, 0.12, solarCosine);
    const float solarLuminosity = max(uniforms.spaceSky.sunDirectionAndIrradianceScale.w, 0.0);
    if (daylightMask <= 0.0 || solarLuminosity <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(uniforms.atmosphericOptics);
    const float rayleighPhase = 0.75 * (1.0 + solarCosine * solarCosine);
    const float3 columnAttenuation = exp(-unpackedOptics.physicalMieAndAbsorption);
    return (0.25 * referenceSolarIrradianceOverPi * rayleighPhase * daylightMask * solarLuminosity * liquidWaterMask) *
           (1.0 - exp(-min(unpackedOptics.physicalRayleigh, float3(0.6)))) * columnAttenuation;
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
                const float3 radiance =
                    evaluateTileAtlasNaturalRadiance(
                        tileSample, rightDirectionStep, downDirectionStep, reflectedIrradiance
                    ) +
                    evaluateFlatMapNadirOceanRayleighAirlight(direction, tileSample.liquidWaterMask);
                const float3 linearColor = applyAgxToneMapping(radiance, exposure);
                const float graticule = max(lineWeight.x, lineWeight.y) * 0.12;
                displayColor = encodeThermalGlobeLinearToWorkingSrgb(
                    lerp(linearColor, float3(0.42, 0.54, 0.68), graticule), input.clipPosition.xy
                );
            }
        } else if (diagnosticMap) {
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
            displayColor = encodeThermalGlobeLinearToWorkingSrgb(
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
        if (regionalMap) {
            displayColor = drawFlatMapPrimeMeridian(displayColor, radiansAtPixel.x, graticuleWidth.x);
        }
    }
    return float4(
        drawFlatSurfaceLocationArrow(displayColor, input.clipCoordinates, pixelSize, uniforms.flatMarkerLocationAndHeading),
        1.0
    );
}

float4 applyThermalGlobeLinearHdrOverlays(
    float3 sceneRadiance, float2 clipCoordinates, float2 pixelSize, float3 normal, float3 rightDirectionStep,
    float3 downDirectionStep, float planetCoverage, float surfaceOverlayCoverage, float3 cameraPosition, float radius,
    bool regionalMap
) {
    const float altitudeUnits = max(uniforms.cameraForwardAndAltitudeUnits.w, 0.0);
    float3 overlayZero = regionalMap
        ? drawGlobePrimeMeridian(float3(0.0), normal, rightDirectionStep, downDirectionStep, surfaceOverlayCoverage)
        : float3(0.0);
    float3 overlayOne = regionalMap
        ? drawGlobePrimeMeridian(float3(1.0), normal, rightDirectionStep, downDirectionStep, surfaceOverlayCoverage)
        : float3(1.0);
    if (regionalMap) {
        overlayZero = drawGlobeAxis(
            overlayZero, clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
            planetCoverage, cameraPosition.y, radius, altitudeUnits
        );
        overlayOne = drawGlobeAxis(
            overlayOne, clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
            planetCoverage, cameraPosition.y, radius, altitudeUnits
        );
    }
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
    if (regionalMap) {
        overlaidColor =
            drawGlobePrimeMeridian(overlaidColor, normal, rightDirectionStep, downDirectionStep, surfaceOverlayCoverage);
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
