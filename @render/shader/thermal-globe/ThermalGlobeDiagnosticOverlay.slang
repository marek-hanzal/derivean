// Flat 2:1 equirectangular map renderer and linear-HDR / SDR diagnostic overlay compositing for ThermalGlobe.
#pragma once

#include "globe-axis/GlobeAxis.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"
#include "thermal-globe/ThermalGlobeSurfaceShading.slang"
#include "thermal-globe/ThermalGlobeVectorOverlay.slang"
#include "world/CameraDisplayTransform.slang"

float4 evaluateThermalGlobeFlatMapOutput(
    ThermalGlobeVertexOutput input, float exposure, float2 pixelSize, bool regionalMap, bool diagnosticMap,
    bool showGrid, bool showVectorOverlay, bool showEdgeOverlay, bool sampleRegionalDerivatives
) {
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
        const ThermalGlobeRegionSample sample =
            regionalMap ? sampleThermalGlobeRegion(direction) : (ThermalGlobeRegionSample)0;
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
    float3 overlayZero = regionalMap
        ? drawGlobeAxis(
              float3(0.0), clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
              planetCoverage, cameraPosition.y, radius)
        : float3(0.0);
    float3 overlayOne = regionalMap
        ? drawGlobeAxis(
              float3(1.0), clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
              planetCoverage, cameraPosition.y, radius)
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
    const float3 displayColor = regionalMap
        ? drawGlobeAxis(
              overlaidColor, clipCoordinates, pixelSize, uniforms.projectedNorthAxis, uniforms.projectedSouthAxis,
              planetCoverage, cameraPosition.y, radius)
        : overlaidColor;
    return float4(
        drawGlobeSurfaceLocationArrow(
            displayColor, normal, rightDirectionStep, downDirectionStep, pixelSize.y, planetCoverage,
            uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale),
        1.0
    );
}
