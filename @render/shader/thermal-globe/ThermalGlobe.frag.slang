// Orbital globe, 2:1 flat map, and space-sky fragment entry point: cancellation-free deep-zoom ray-sphere
// intersection (Haines, Gunther & Akenine-Moller 2019), cubed-sphere quadtree tile atlas + contours, atmospheric
// shell, orbital cloud deck, linear-HDR output, and Voronoi diagnostic overlays.
#include "aurora-airglow/AuroraAirglowPhysics.slang"
#include "filmic-post-process/HighDynamicRangeDisplayOutput.slang"
#include "globe-axis/GlobeAxis.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "thermal-globe/ThermalGlobeDiagnosticOverlay.slang"
#include "thermal-globe/ThermalGlobeSurfaceShading.slang"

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
    const uint displayOutputMode = uint(max(uniforms.displayOutputModeAndPaperWhiteNits.x, 0.0) + 0.5);
    const float paperWhiteLuminanceNits = uniforms.displayOutputModeAndPaperWhiteNits.y;

    // 2:1 Equirectangular Flat Map Mode (Tab).
    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float4 flatMapStandardDynamicRange = evaluateThermalGlobeFlatMapOutput(
            input, exposure, pixelSize, regionalMap, diagnosticMap, showGrid, showVectorOverlay, showEdgeOverlay,
            sampleRegionalDerivatives
        );
        return float4(
            encodeStandardDynamicRangeColorForDisplayOutput(
                flatMapStandardDynamicRange.rgb, displayOutputMode, paperWhiteLuminanceNits, input.clipPosition.xy),
            flatMapStandardDynamicRange.a
        );
    }

    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 cameraPosition = uniforms.cameraPositionAndRadius.xyz;
    const float radius = uniforms.cameraPositionAndRadius.w;
    const float3 ray = normalize(input.worldRay);
    const float pixelAngle = max(length(rightRayStep), length(downRayStep)) / length(input.worldRay);
    const MoonDiscSample moon = evaluateMoonDisc(ray, pixelAngle, uniforms.spaceSky);

    const bool outputLinearHdr = uniforms.outputModeAndPadding.x != 0u && !diagnosticMap;

    float planetCoverage = 0.0;
    float3 normal = float3(0.0, 1.0, 0.0);
    float3 rightDirectionStep = float3(0.0);
    float3 downDirectionStep = float3(0.0);
    float3 atmosphereTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphereInscatter = float3(0.0, 0.0, 0.0);
    float sunHeightAboveLimbRadians = skyPi;
    float3 observerUpDirection = float3(0.0);
    bool foregroundMoon = false;
    float3 globeColor = float3(0.0);
    float3 foregroundLinear = float3(0.0);
    float surfaceOverlayCoverage = 0.0;
    uint locatedRegion = 0u;
    ThermalGlobeEdgeSample edgeSample;
    edgeSample.gridDistancePixels = 1.0e6;
    edgeSample.overlayColor = float3(0.0);
    edgeSample.overlayCoverage = 0.0;

    if (radius > 0.0) {
        // Cancellation-free ray-sphere intersection (Haines, Gunther & Akenine-Moller 2019, Ray Tracing Gems Ch. 7).
        const float3 cameraForward = uniforms.cameraForwardAndAltitudeUnits.xyz;
        const float altitudeUnits = max(uniforms.cameraForwardAndAltitudeUnits.w, 0.0);
        const float3 cameraUnit = -cameraForward;
        const float projectedDistance = (radius + altitudeUnits) * dot(cameraForward, ray);
        const float3 closestPoint = cameraUnit * radius + (cameraUnit * altitudeUnits + ray * projectedDistance);
        const float signedDistanceSquared = radius * radius - dot(closestPoint, closestPoint);
        const float halfPixelDistanceSquared = max(0.5 * fwidth(signedDistanceSquared), 1.0e-6);
        planetCoverage = projectedDistance > 0.0
            ? smoothstep(-halfPixelDistanceSquared, halfPixelDistanceSquared, signedDistanceSquared)
            : 0.0;

        const float quadraticConstant = altitudeUnits * (2.0 * radius + altitudeUnits);
        const float farIntersectionDistance = max(projectedDistance + sqrt(max(signedDistanceSquared, 0.0)), 1.0e-6);
        const float distanceToSurface = quadraticConstant / farIntersectionDistance;
        normal = normalize(cameraUnit * radius + (cameraUnit * altitudeUnits + ray * distanceToSurface));

        const float metersPerUnit = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
        foregroundMoon = planetCoverage > 0.0 && moon.nearDistanceMeters > 0.0 &&
            moon.nearDistanceMeters < distanceToSurface * metersPerUnit;
        const bool tileAtlasReady = uniforms.outputModeAndPadding.z != 0u;
        const bool isElevationLayer = diagnosticMap && (uniforms.outputModeAndPadding.y != 0u);
        const bool useTileAtlasShading = regionalMap && tileAtlasReady && (!diagnosticMap || isElevationLayer);
        const bool sampleSurfaceDirections =
            regionalMap || sampleRegionalDerivatives || useTileAtlasShading || uniforms.globeMarkerNormalAndDepth.w > 0.0;
        rightDirectionStep = sampleSurfaceDirections ? ddx(normal) : float3(0.0);
        downDirectionStep = sampleSurfaceDirections ? ddy(normal) : float3(0.0);

        // Physical atmospheric shell (Bruneton & Neyret 2008) — strictly 0.0 when surfacePressureScale == 0.0.
        const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
        const float3 sunDirection = uniforms.spaceSky.sunDirectionAndIrradianceScale.xyz;
        if (atmospherePressureScale > 0.0 && !diagnosticMap && uniforms.mapScaleAndVisibility.w > 0.5) {
            const float solarLuminosity = uniforms.spaceSky.sunDirectionAndIrradianceScale.w;
            const float visibleSurfaceMeters = planetCoverage > 0.5 ? (distanceToSurface * metersPerUnit) : -1.0;
            atmosphereInscatter = evaluateAtmosphericShellRadiance(
                ray, sunDirection, solarLuminosity, cameraPosition * metersPerUnit,
                uniforms.atmosphericShellParameters.z, uniforms.atmosphericShellParameters.y,
                atmospherePressureScale, asin(clamp(uniforms.spaceSky.solarDiscAndEclipseModes.x, 0.0, 1.0)),
                uniforms.atmosphericOptics, atmosphereTransmittance, visibleSurfaceMeters,
                // Intentional orbital quadrature trade-off: enableLocalGroundFog = false avoids shallow-fog undersampling.
                uniforms.spaceSky.eclipseGeometry, uniforms.spaceSky.solarDiscAndEclipseModes.w > 0.5, false
            );
            const float upperAtmosphereEmissionScale =
                uniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.w;
            if (upperAtmosphereEmissionScale > 1.0e-4) {
                atmosphereInscatter += evaluateOrbitalAuroraAndAirglowAlongRay(
                    cameraPosition * metersPerUnit, ray, uniforms.atmosphericShellParameters.z,
                    uniforms.atmosphericShellParameters.y, sunDirection, uniforms.displayOutputModeAndPaperWhiteNits.z,
                    upperAtmosphereEmissionScale);
            }
        }

        observerUpDirection = cameraUnit;
        sunHeightAboveLimbRadians = evaluateSunHeightAbovePlanetLimbRadians(cameraPosition, radius, sunDirection);
        float3 foregroundSolarVeil = float3(0.0);
        if (!diagnosticMap && planetCoverage > 0.0 && uniforms.spaceSky.solarDiscAndEclipseModes.x > 0.0 &&
            uniforms.spaceSky.sunDirectionAndIrradianceScale.w > 0.0 && dot(ray, sunDirection) > 0.96) {
            const DisplayedSolarVisibility limbVisibility =
                evaluateDisplayedSolarVisibility(uniforms.spaceSky, sunHeightAboveLimbRadians, observerUpDirection);
            foregroundSolarVeil = evaluateSolarOpticalGlare(ray, 1.0, uniforms.spaceSky, limbVisibility);
        }

        if (planetCoverage > 0.0) {
            const bool needVoronoiRegion =
                regionalMap && (!useTileAtlasShading || showGrid || showVectorOverlay || showEdgeOverlay);
            const ThermalGlobeRegionSample sample =
                needVoronoiRegion ? sampleThermalGlobeRegion(normal) : (ThermalGlobeRegionSample)0;
            locatedRegion = sample.nearestCell;
            if (showGrid || showEdgeOverlay) {
                edgeSample = evaluateThermalGlobeEdges(
                    locatedRegion, normal, rightDirectionStep, downDirectionStep, showGrid, showEdgeOverlay
                );
            }
            globeColor = useTileAtlasShading
                ? evaluateTileAtlasOrbitalPlanetShadedColor(
                      input, normal, rightDirectionStep, downDirectionStep, ray, sunDirection, atmosphereTransmittance,
                      atmosphereInscatter, foregroundSolarVeil, atmospherePressureScale, exposure, diagnosticMap,
                      outputLinearHdr)
                : evaluateOrbitalPlanetShadedColor(
                      input, sample, normal, ray, sunDirection, atmosphereTransmittance, atmosphereInscatter,
                      foregroundSolarVeil, atmospherePressureScale, exposure, regionalMap, diagnosticMap, outputLinearHdr);
        }

        const float3 foregroundMoonColor = foregroundMoon
            ? (outputLinearHdr ? ((moon.radiance + foregroundSolarVeil) * exposure)
                               : applyAgxToneMapping(moon.radiance + foregroundSolarVeil, exposure))
            : float3(0.0);
        const float3 globeLinear = diagnosticMap ? decodeSrgbToLinear(globeColor) : globeColor;
        foregroundLinear = foregroundMoon ? lerp(globeLinear, foregroundMoonColor, moon.coverage) : globeLinear;
        surfaceOverlayCoverage = foregroundMoon ? planetCoverage * (1.0 - moon.coverage) : planetCoverage;
    }

    // Single compositeSpaceSky call site shared across pure-space-sky, linear-HDR, and SDR orbital limbs to keep
    // compiled Metal fragment code compact and avoid register-occupancy cliffs across all modes.
    float3 limbRadiance = float3(0.0);
    if (planetCoverage < 1.0) {
        const float3 skyRadiance = compositeSpaceSky(
            input.worldRay, rightRayStep, downRayStep, pixelAngle, moon, uniforms.spaceSky,
            sunHeightAboveLimbRadians, observerUpDirection
        );
        limbRadiance = skyRadiance * atmosphereTransmittance + atmosphereInscatter;
    }

    if (radius <= 0.0) {
        if (outputLinearHdr) {
            return float4(min(max(limbRadiance * exposure, float3(0.0)), float3(65000.0)), 1.0);
        }
        const float3 standardDynamicRangeSky =
            encodeThermalGlobeLinearToWorkingSrgb(applyAgxToneMapping(limbRadiance, exposure), input.clipPosition.xy);
        return float4(
            encodeStandardDynamicRangeColorForDisplayOutput(
                standardDynamicRangeSky, displayOutputMode, paperWhiteLuminanceNits, input.clipPosition.xy),
            1.0
        );
    }

    if (outputLinearHdr) {
        const float3 sceneRadiance =
            planetCoverage < 1.0 ? lerp(limbRadiance * exposure, foregroundLinear, planetCoverage) : foregroundLinear;
        return applyThermalGlobeLinearHdrOverlays(
            sceneRadiance, input.clipCoordinates, pixelSize, normal, rightDirectionStep, downDirectionStep,
            planetCoverage, surfaceOverlayCoverage, cameraPosition, radius, regionalMap
        );
    }

    float3 shadedColor;
    if (planetCoverage >= 1.0) {
        shadedColor = (!foregroundMoon && diagnosticMap)
            ? globeColor
            : encodeThermalGlobeLinearToWorkingSrgb(foregroundLinear, input.clipPosition.xy);
    } else {
        const float3 skyColor = applyAgxToneMapping(limbRadiance, exposure);
        shadedColor =
            encodeThermalGlobeLinearToWorkingSrgb(lerp(skyColor, foregroundLinear, planetCoverage), input.clipPosition.xy);
    }

    const float4 standardDynamicRangeOutput = applyThermalGlobeSdrOverlays(
        shadedColor, edgeSample, locatedRegion, input.clipCoordinates, pixelSize, normal, rightDirectionStep,
        downDirectionStep, planetCoverage, surfaceOverlayCoverage, cameraPosition, radius, regionalMap, showGrid,
        showEdgeOverlay, showVectorOverlay
    );
    return float4(
        encodeStandardDynamicRangeColorForDisplayOutput(
            standardDynamicRangeOutput.rgb, displayOutputMode, paperWhiteLuminanceNits, input.clipPosition.xy),
        standardDynamicRangeOutput.a
    );
}
