#include "globe-axis/GlobeAxis.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"
#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"
#include "thermal-globe/FaultTraces.slang"
#include "thermal-globe/IntersectGlobeColumns.slang"
#include "thermal-globe/MagmaPaths.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "thermal-globe/PlateMotion.slang"
#include "world/CameraDisplayTransform.slang"

// Positions in the eclipse geometry are in units of the reference radius.
float3 shadeGlobeSurface(float3 position, float3 normal, float facing, float exposure) {
    const float3 radial = normalize(position);
    const float3 sunDirection = uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.w > 0.0 ?
        normalize(uniforms.spaceSky.eclipseGeometry.sunCenterAndRadius.xyz - position) :
        uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
    float sunlight = dot(radial, sunDirection) > 0.0 ?
        saturate(dot(normal, sunDirection)) * uniforms.spaceSky.sunDirectionAndIrradianceScale.w : 0.0;
    if (sunlight > 0.0 && uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5) {
        sunlight *= evaluatePlanetSolarVisibility(position, radial, uniforms.spaceSky.eclipseGeometry);
    }
    const float previewFill = 0.017 + 0.020 * facing;
    const float reflectedLight = uniforms.mapScaleAndVisibility.w > 0.5 ? 0.20 : previewFill + 0.44 * sunlight;
    return applyAgxToneMapping(float3(0.86, 0.91, 1.0) * reflectedLight, exposure);
}

[shader("fragment")]
float4 fragmentMain(ThermalGlobeVertexOutput input) : SV_Target {
    const float exposure = 0.94;
    const float2 pixelSize = max(fwidth(input.clipCoordinates), float2(0.00001));
    const bool regionalMap = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.x > 0.5;
    const bool diagnosticMap = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.y > 0.5;
    const bool perCellColors = uniforms.regionalGridCounts.z > 1u;
    const bool displaced = any(uniforms.mapCenterRadiansAndHeightBoundsMeters.zw != 0.0);
    const bool showFaults = uniforms.regionalGridCounts.w == 1u;
    const bool showMotionLayer = uniforms.regionalGridCounts.w == 2u || uniforms.regionalGridCounts.w == 3u;
    const bool showMagma = uniforms.regionalGridCounts.w == 4u;
    const bool showSymbols = showMotionLayer || showMagma;
    const bool showGrid = regionalMap && uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.z > 0.5;
    const bool sampleMapDirections = showGrid || showFaults || showSymbols;

    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float2 normalizedCoordinates = input.clipCoordinates / uniforms.mapScaleAndVisibility.xy;
        const float2 degreesAtPixel =
            normalizedCoordinates * float2(180.0, 90.0) + degrees(uniforms.mapCenterRadiansAndHeightBoundsMeters.xy);
        const float2 graticuleWidth = fwidth(degreesAtPixel);
        // An equirectangular pixel centered exactly at a pole would map
        // every longitude to one direction. Sample the inner half pixel
        // for lines so a polar meridian does not fill the entire row.
        const float latitudeLimit = 90.0 - 0.5 * graticuleWidth.y;
        const float2 location = showFaults || showMotionLayer ?
            float2(degreesAtPixel.x, clamp(degreesAtPixel.y, -latitudeLimit, latitudeLimit)) : degreesAtPixel;
        const float3 direction = directionFromThermalMapCoordinates(location);
        const float3 rightDirectionStep = sampleMapDirections ? ddx(direction) : float3(0.0);
        const float3 downDirectionStep = sampleMapDirections ? ddy(direction) : float3(0.0);
        const float2 graticuleDistance = abs(frac(degreesAtPixel / 30.0 + 0.5) - 0.5) * 30.0;
        const bool insideMap = abs(normalizedCoordinates.x) <= 1.0 && abs(degreesAtPixel.y) <= 90.0;
        const float2 lineWeight = 1.0 - smoothstep(float2(0.0), graticuleWidth, graticuleDistance);
        float3 displayColor = float3(0.015, 0.014, 0.022);
        if (insideMap) {
            GlobeRegion region = {};
            if (perCellColors || showGrid || showFaults || displaced) {
                region = locateThermalGlobeRegion(direction);
            }
            if (showFaults) {
                displayColor = faultBackground;
            } else if (diagnosticMap) {
                displayColor = loadGlobeCellVisual(globeVisualIndex(region)).xyz;
            } else {
                const float height = displaced ? loadGlobeCellVisual(globeColumnIndex(region)).w : 0.0;
                const float reference = uniforms.cameraPositionAndRadius.w * uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
                const float3 linearColor = shadeGlobeSurface(direction * (1.0 + height / reference), direction, 1.0, exposure);
                const float graticule = regionalMap ? 0.0 : max(lineWeight.x, lineWeight.y) * 0.14;
                displayColor = encodeLinearToSrgb(lerp(linearColor, float3(0.45, 0.58, 0.72), graticule));
            }
            if (showGrid || showFaults) {
                const float distancePixels = gridDistancePixels(region, direction, rightDirectionStep, downDirectionStep);
                if (showGrid) {
                    displayColor = drawThermalGlobeGrid(displayColor, distancePixels, 1.0);
                }
                if (showFaults) {
                    displayColor = drawFaultTraces(displayColor, region, direction, rightDirectionStep, downDirectionStep,
                                                   distancePixels, 1.0);
                }
            }
            if (showMotionLayer) {
                displayColor = drawPlateMotion(displayColor, region, direction, rightDirectionStep, downDirectionStep,
                                               input.clipCoordinates, pixelSize, 1.0);
            } else if (showMagma) {
                displayColor = drawMagmaPath(displayColor, region, direction, rightDirectionStep, downDirectionStep,
                                             input.clipCoordinates, pixelSize, 1.0);
            }
        }
        return float4(drawFlatSurfaceLocationArrow(displayColor, input.clipCoordinates, pixelSize,
            uniforms.flatMarkerLocationAndHeading, showSymbols), 1.0);
    }

    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 cameraPosition = uniforms.cameraPositionAndRadius.xyz;
    const float radius = uniforms.cameraPositionAndRadius.w;
    const float3 ray = normalize(input.worldRay);
    const float projectedDistance = dot(-cameraPosition, ray);
    const float3 closest = cameraPosition + projectedDistance * ray;
    const float signedDistanceSquared = radius * radius - dot(closest, closest);
    const float halfPixelDistanceSquared = max(0.5 * fwidth(signedDistanceSquared), 1.0e-6);
    float planetCoverage = projectedDistance > 0.0 ?
        smoothstep(-halfPixelDistanceSquared, halfPixelDistanceSquared, signedDistanceSquared) : 0.0;
    float distanceFromClosest = -sqrt(max(signedDistanceSquared, 0.0));
    float3 surfaceNormal = float3(0.0);
    GlobeRegion locatedRegion = {};
    if (displaced && projectedDistance > 0.0) {
        planetCoverage = intersectGlobeColumns(closest, ray, halfPixelDistanceSquared,
                                               distanceFromClosest, surfaceNormal, locatedRegion);
    }
    // Sample the projected direction across the whole pixel quad, including at the limb.
    const float distanceToSurface = projectedDistance + distanceFromClosest;
    const float3 position = closest + ray * distanceFromClosest;
    const float3 normal = normalize(position);
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(input.worldRay);
    const MoonDiscSample moon = evaluateMoonDisc(ray, pixelAngle, uniforms.spaceSky);
    const bool foregroundMoon = planetCoverage > 0.0 && moon.nearDistanceMeters > 0.0 &&
        moon.nearDistanceMeters < distanceToSurface * uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
    const bool sampleSurfaceDirections = sampleMapDirections || uniforms.globeMarkerNormalAndDepth.w > 0.0;
    const float3 rightDirectionStep = sampleSurfaceDirections ? ddx(normal) : float3(0.0);
    const float3 downDirectionStep = sampleSurfaceDirections ? ddy(normal) : float3(0.0);
    float3 globeColor = float3(0.0);
    float edgeDistancePixels = 1.0e6;
    if (planetCoverage > 0.0) {
        if (!displaced && (perCellColors || showGrid || showFaults)) {
            locatedRegion = locateThermalGlobeRegion(normal);
        }
        if (showGrid || showFaults) {
            edgeDistancePixels = gridDistancePixels(locatedRegion, normal, rightDirectionStep, downDirectionStep);
        }
        if (showFaults) {
            globeColor = faultBackground;
        } else if (diagnosticMap) {
            globeColor = loadGlobeCellVisual(globeVisualIndex(locatedRegion)).xyz;
        } else {
            const float3 facingNormal = displaced ? surfaceNormal : normal;
            globeColor = shadeGlobeSurface(position / radius, facingNormal, saturate(dot(facingNormal, -ray)), exposure);
        }
    }
    const float3 foregroundMoonColor = foregroundMoon ? applyAgxToneMapping(moon.radiance, exposure) : float3(0.0);
    float3 shadedColor;
    if (planetCoverage >= 1.0) {
        shadedColor = foregroundMoon ?
            encodeLinearToSrgb(lerp(diagnosticMap ? decodeSrgbToLinear(globeColor) : globeColor, foregroundMoonColor, moon.coverage)) :
            (diagnosticMap ? globeColor : encodeLinearToSrgb(globeColor));
    } else {
        // Only the uncovered fraction of a limb pixel can receive light from the distant sky.
        const float3 skyRadiance = compositeSpaceSky(input.worldRay, rightRayStep, downRayStep, pixelAngle, moon, uniforms.spaceSky);
        const float3 skyColor = applyAgxToneMapping(skyRadiance, exposure);
        if (foregroundMoon) {
            const float3 globeLinear = diagnosticMap ? decodeSrgbToLinear(globeColor) : globeColor;
            const float3 planetAndMoon = lerp(globeLinear, foregroundMoonColor, moon.coverage);
            shadedColor = encodeLinearToSrgb(lerp(skyColor, planetAndMoon, planetCoverage));
        } else {
            shadedColor = diagnosticMap ? lerp(encodeLinearToSrgb(skyColor), globeColor, planetCoverage) :
                encodeLinearToSrgb(lerp(skyColor, globeColor, planetCoverage));
        }
    }
    const float surfaceOverlayCoverage = foregroundMoon ? planetCoverage * (1.0 - moon.coverage) : planetCoverage;
    const float3 overlaidColor = showGrid ? drawThermalGlobeGrid(shadedColor, edgeDistancePixels, surfaceOverlayCoverage) : shadedColor;
    float3 displayColor = regionalMap ? drawGlobeAxis(overlaidColor, input.clipCoordinates, pixelSize,
        uniforms.projectedGlobeAxis, planetCoverage, cameraPosition.y, radius) : overlaidColor;
    if (showFaults && surfaceOverlayCoverage > 0.0) {
        displayColor = drawFaultTraces(displayColor, locatedRegion, normal, rightDirectionStep, downDirectionStep,
                                      edgeDistancePixels, surfaceOverlayCoverage);
    }
    if (showMotionLayer && surfaceOverlayCoverage > 0.0) {
        displayColor = drawPlateMotion(displayColor, locatedRegion, normal, rightDirectionStep, downDirectionStep,
                                       input.clipCoordinates, pixelSize, surfaceOverlayCoverage);
    } else if (showMagma && surfaceOverlayCoverage > 0.0) {
        displayColor = drawMagmaPath(displayColor, locatedRegion, normal, rightDirectionStep, downDirectionStep,
                                     input.clipCoordinates, pixelSize, surfaceOverlayCoverage);
    }
    return float4(drawGlobeSurfaceLocationArrow(displayColor, normal, rightDirectionStep, downDirectionStep,
        pixelSize.y, planetCoverage, uniforms.globeMarkerNormalAndDepth, uniforms.globeMarkerHeadingAndProjectionScale,
        showSymbols), 1.0);
}
