#include "globe-axis/GlobeAxis.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/ThermalGlobeUniforms.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/ThermalGlobeExposure.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "world/CameraDisplayTransform.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(ThermalGlobeVertexOutput input) : SV_Target {
    const float exposure = 0.94;
    const float2 pixelSize = max(fwidth(input.clipCoordinates), float2(0.00001));
    const bool regionalMap = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.x > 0.5;
    const bool diagnosticMap = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.y > 0.5;
    const bool showGrid = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.z > 0.5;
    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float2 normalizedCoordinates = input.clipCoordinates / uniforms.mapScaleAndVisibility.xy;
        const float2 degreesAtPixel =
            normalizedCoordinates * float2(180.0, 90.0) + degrees(uniforms.temperatureEmissivityAndMapCenter.zw);
        const float3 direction = regionalMap ? directionFromThermalMapCoordinates(degreesAtPixel) : float3(0.0);
        const float3 rightDirectionStep = showGrid ? ddx(direction) : float3(0.0);
        const float3 downDirectionStep = showGrid ? ddy(direction) : float3(0.0);
        const float2 graticuleDistance = abs(frac(degreesAtPixel / 30.0 + 0.5) - 0.5) * 30.0;
        const float2 graticuleWidth = fwidth(degreesAtPixel);
        const bool insideMap = abs(normalizedCoordinates.x) <= 1.0 && abs(degreesAtPixel.y) <= 90.0;
        const float2 lineWeight = 1.0 - smoothstep(float2(0.0), graticuleWidth, graticuleDistance);
        float3 displayColor = float3(0.015, 0.014, 0.022);
        if (insideMap) {
            const int region = regionalMap ? locateThermalGlobeRegion(direction, uniforms) : 0;
            const float3 regionColor = uniforms.regionalColors[region].xyz;
            if (diagnosticMap) {
                displayColor = regionColor;
            } else {
                const float3 emission = regionalMap ? compressThermalGlobeHighlights(regionColor) : input.previewEmissionRadiance;
                const float3 linearColor = applyAgxToneMapping(emission + float3(0.09, 0.10, 0.12), exposure);
                const float graticule = regionalMap ? 0.0 : max(lineWeight.x, lineWeight.y) * 0.14;
                displayColor = encodeLinearToSrgb(lerp(linearColor, float3(0.45, 0.58, 0.72), graticule));
            }
            if (showGrid) {
                displayColor = drawThermalGlobeGrid(displayColor,
                    thermalGlobeGridDistancePixels(region, direction, rightDirectionStep, downDirectionStep, uniforms), 1.0);
            }
        }
        return float4(drawFlatSurfaceLocationArrow(displayColor, input.clipCoordinates, pixelSize, uniforms.flatMarkerLocationAndHeading), 1.0);
    }

    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 cameraPosition = uniforms.cameraPositionAndRadius.xyz;
    const float radius = uniforms.cameraPositionAndRadius.w;
    const float3 ray = normalize(input.worldRay);
    const float projectedDistance = dot(-cameraPosition, ray);
    const float distanceSquared = dot(cameraPosition, cameraPosition) - projectedDistance * projectedDistance;
    const float signedDistanceSquared = radius * radius - distanceSquared;
    const float halfPixelDistanceSquared = max(0.5 * fwidth(signedDistanceSquared), 1.0e-6);
    const float planetCoverage = projectedDistance > 0.0 ?
        smoothstep(-halfPixelDistanceSquared, halfPixelDistanceSquared, signedDistanceSquared) : 0.0;

    // Sample the projected direction across the whole pixel quad, including at the limb.
    const float distanceToSurface = projectedDistance - sqrt(max(signedDistanceSquared, 0.0));
    const float3 normal = normalize(cameraPosition + ray * distanceToSurface);
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(input.worldRay);
    const MoonDiscSample moon = evaluateMoonDisc(ray, pixelAngle, uniforms.spaceSky);
    const bool foregroundMoon = planetCoverage > 0.0 && moon.nearDistanceMeters > 0.0 &&
        moon.nearDistanceMeters < distanceToSurface * uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
    const bool sampleSurfaceDirections = showGrid || uniforms.globeMarkerNormalAndDepth.w > 0.0;
    const float3 rightDirectionStep = sampleSurfaceDirections ? ddx(normal) : float3(0.0);
    const float3 downDirectionStep = sampleSurfaceDirections ? ddy(normal) : float3(0.0);
    float3 globeColor = float3(0.0);
    float gridDistance = 1.0e6;
    if (planetCoverage > 0.0) {
        const int region = regionalMap ? locateThermalGlobeRegion(normal, uniforms) : 0;
        const float3 regionColor = uniforms.regionalColors[region].xyz;
        if (showGrid) gridDistance = thermalGlobeGridDistancePixels(region, normal, rightDirectionStep, downDirectionStep, uniforms);
        if (diagnosticMap) {
            globeColor = regionColor;
        } else {
            const float3 sunDirection = uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w > 0.0 ?
                normalize(uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - normal) :
                uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
            float sunlight = saturate(dot(normal, sunDirection)) * uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
            if (sunlight > 0.0 && uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5) {
                sunlight *= evaluatePlanetSolarVisibility(normal, normal, uniforms.spaceSky.eclipseGeometry);
            }
            const float previewFill = 0.017 + 0.020 * saturate(dot(normal, -ray));
            const float reflectedLight = uniforms.mapScaleAndVisibility.w > 0.5 ? 0.20 : previewFill + 0.44 * sunlight;
            const float3 emission = regionalMap ? compressThermalGlobeHighlights(regionColor) : input.previewEmissionRadiance;
            globeColor = applyAgxToneMapping(emission + float3(0.86, 0.91, 1.0) * reflectedLight, exposure);
        }
    }
    const float3 foregroundMoonColor = foregroundMoon ? applyAgxToneMapping(moon.radiance, exposure) : float3(0.0);
    if (planetCoverage >= 1.0) {
        const float3 shadedColor = foregroundMoon ?
            encodeLinearToSrgb(lerp(diagnosticMap ? decodeSrgbToLinear(globeColor) : globeColor, foregroundMoonColor, moon.coverage)) :
            (diagnosticMap ? globeColor : encodeLinearToSrgb(globeColor));
        const float3 gridColor = showGrid ? drawThermalGlobeGrid(shadedColor, gridDistance, 1.0) : shadedColor;
        const float3 displayColor = regionalMap ? drawGlobeAxis(gridColor, input.clipCoordinates, pixelSize,
            uniforms.projectedGlobeAxis, 1.0, cameraPosition.y, radius) : gridColor;
        return float4(drawGlobeSurfaceLocationArrow(displayColor, normal, rightDirectionStep, downDirectionStep,
            pixelSize.y, 1.0, uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale), 1.0);
    }

    // Only the uncovered fraction of a limb pixel can receive light from the distant sky.
    const float3 skyRadiance = compositeSpaceSky(input.worldRay, rightRayStep, downRayStep, pixelAngle, moon, uniforms.spaceSky);
    const float3 skyColor = applyAgxToneMapping(skyRadiance, exposure);
    float3 shadedColor;
    if (foregroundMoon) {
        const float3 globeLinear = diagnosticMap ? decodeSrgbToLinear(globeColor) : globeColor;
        const float3 planetAndMoon = lerp(globeLinear, foregroundMoonColor, moon.coverage);
        shadedColor = encodeLinearToSrgb(lerp(skyColor, planetAndMoon, planetCoverage));
    } else {
        shadedColor = diagnosticMap ? lerp(encodeLinearToSrgb(skyColor), globeColor, planetCoverage) :
            encodeLinearToSrgb(lerp(skyColor, globeColor, planetCoverage));
    }
    const float3 gridColor = showGrid ? drawThermalGlobeGrid(shadedColor, gridDistance, planetCoverage) : shadedColor;
    const float3 displayColor = regionalMap ? drawGlobeAxis(gridColor, input.clipCoordinates, pixelSize,
        uniforms.projectedGlobeAxis, planetCoverage, cameraPosition.y, radius) : gridColor;
    return float4(drawGlobeSurfaceLocationArrow(displayColor, normal, rightDirectionStep, downDirectionStep,
        pixelSize.y, planetCoverage, uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale), 1.0);
}
