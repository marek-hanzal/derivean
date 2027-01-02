// Cohesive depth-bounded foreground 3D volumetric cloud and high-cirrus aerial perspective for chart-space terrain
// pixels (252 lines). Uses an exact convex-ball early-out (zero cloud cost when observer and terrain both sit below
// cloud base) and transforms chart vectors into planetary world space so foreground clouds match PlanetSurfaceSky.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceValleyHaze.slang"
#include "world/HighCirrusCloudSheet.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

float3 transformChartVectorToPlanetaryWorld(
    float3 chartVector, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld
) {
    if (dot(chartUpWorld, chartUpWorld) <= 0.5) {
        return chartVector;
    }
    return chartEastWorld * chartVector.x + chartUpWorld * chartVector.y + chartSouthWorld * chartVector.z;
}

EclipseGeometry transformChartEclipseGeometryToWorld(
    EclipseGeometry localEclipseGeometry, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld
) {
    EclipseGeometry worldEclipseGeometry;
    worldEclipseGeometry.sunCenterAndRadius = float4(
        transformChartVectorToPlanetaryWorld(
            localEclipseGeometry.sunCenterAndRadius.xyz, chartEastWorld, chartUpWorld, chartSouthWorld
        ),
        localEclipseGeometry.sunCenterAndRadius.w
    );
    worldEclipseGeometry.moonCenterAndRadius = float4(
        transformChartVectorToPlanetaryWorld(
            localEclipseGeometry.moonCenterAndRadius.xyz, chartEastWorld, chartUpWorld, chartSouthWorld
        ),
        localEclipseGeometry.moonCenterAndRadius.w
    );
    return worldEclipseGeometry;
}

HighCirrusDualCrossingSample mergeMidLayerAndCirrusCrossings(
    VolumetricCloudDualCrossingSample midLayerSample, HighCirrusDualCrossingSample cirrusSample
) {
    HighCirrusDualCrossingSample mergedUpperLayers;
    mergedUpperLayers.nearCrossing =
        compositeTwoVolumetricCloudSamples(midLayerSample.nearCrossing, cirrusSample.nearCrossing);
    mergedUpperLayers.farCrossing =
        compositeTwoVolumetricCloudSamples(midLayerSample.farCrossing, cirrusSample.farCrossing);
    return mergedUpperLayers;
}

AtmosphericDualCrossingCloudInputs buildOrderedCloudLayersFromDualCrossings(
    VolumetricCloudDualCrossingSample cumulusSample, HighCirrusDualCrossingSample cirrusSample
) {
    AtmosphericDualCrossingCloudInputs cloudLayers;
    cloudLayers.nearCumulus = buildAtmosphericCloudInputLayer(
        cumulusSample.nearCrossing.hitCloudDeck, cumulusSample.nearCrossing.radiance,
        cumulusSample.nearCrossing.transmittance, cumulusSample.nearCrossing.meanHitDistanceMeters
    );
    cloudLayers.farCumulus = buildAtmosphericCloudInputLayer(
        cumulusSample.farCrossing.hitCloudDeck, cumulusSample.farCrossing.radiance,
        cumulusSample.farCrossing.transmittance, cumulusSample.farCrossing.meanHitDistanceMeters
    );
    cloudLayers.nearCirrus = buildAtmosphericCloudInputLayer(
        cirrusSample.nearCrossing.hitCloudDeck, cirrusSample.nearCrossing.radiance,
        cirrusSample.nearCrossing.transmittance, cirrusSample.nearCrossing.meanHitDistanceMeters
    );
    cloudLayers.farCirrus = buildAtmosphericCloudInputLayer(
        cirrusSample.farCrossing.hitCloudDeck, cirrusSample.farCrossing.radiance,
        cirrusSample.farCrossing.transmittance, cirrusSample.farCrossing.meanHitDistanceMeters
    );
    return cloudLayers;
}

void checkSurfaceForegroundCloudIntersection(
    float3 localObserverPositionMeters, float3 surfacePointMeters, float planetRadiusMeters,
    AtmosphericOpticalUniforms optics, out bool mayIntersectCumulusOut, out bool mayIntersectCirrusOut
) {
    const float maximumEndpointRadiusMeters = max(length(localObserverPositionMeters), length(surfacePointMeters));
    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float cloudPeakExtinction = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0);
    const float cloudInnerRadiusMeters = planetRadiusMeters + cloudBaseAltitudeMeters;
    mayIntersectCumulusOut = cloudCoverage > 1.0e-4 && cloudThicknessMeters > 1.0 &&
        cloudPeakExtinction > 1.0e-8 && maximumEndpointRadiusMeters > cloudInnerRadiusMeters;

    const float cirrusAltitudeMeters = optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.x;
    const float cirrusOpticalDepthPeak = max(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.y, 0.0);
    const float cirrusCoverage = saturate(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z);
    const float cirrusInnerRadiusMeters = planetRadiusMeters + max(100.0, cirrusAltitudeMeters - 400.0);
    mayIntersectCirrusOut = cirrusCoverage > 1.0e-4 && cirrusAltitudeMeters > 500.0 &&
        cirrusOpticalDepthPeak > 1.0e-5 && maximumEndpointRadiusMeters > cirrusInnerRadiusMeters;
}

void evaluateSurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, Sampler3D<half4> aerialInscatterVolume,
    Sampler3D<half4> aerialOpticalDepthVolume, AtmosphereLookupSamplingUniforms lookupUniforms, float3 surfacePointMeters,
    float3 surfaceOffsetFromEyeMeters, float3 localObserverPositionMeters, float3 localSunDirectionUnit,
    float solarLuminosityScale, float3 localMoonDirectionUnit, float lunarIrradianceScale, float planetRadiusMeters,
    float densityScaleHeightMeters, float atmospherePressureScale, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, EclipseGeometry localEclipseGeometry, bool enableLunarEclipse,
    float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld, float2 clipPositionPixels,
    out float3 airTransmittanceOut, out float3 airInscatterOut, float lunarEclipseUmbraDepth = 0.0,
    float4 valleyHazeParameters = float4(0.0, 0.0, 0.0, 0.0), float precomputedNormalizedEyeHeight = -1.0,
    float precomputedViewDistanceMeters = -1.0, float precomputedSurfaceRadiusMeters = -1.0,
    float3 precomputedRadialUpUnit = float3(0.0, 0.0, 0.0), float3 terrainBounceRadianceRgb = float3(0.0, 0.0, 0.0),
    bool deferNearFieldToVolumetricFog = false, float cloudWindDriftSeconds = 0.0
) {
    airTransmittanceOut = float3(1.0, 1.0, 1.0);
    airInscatterOut = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale <= 0.0) {
        return;
    }
    const float viewDistanceMeters =
        precomputedViewDistanceMeters > 0.0 ? precomputedViewDistanceMeters : length(surfaceOffsetFromEyeMeters);
    if (viewDistanceMeters <= 1.0e-3) {
        return;
    }
    const float precomputedObserverDensity =
        lookupUniforms.aerialRangeAndLookupFlags.z > 0.5 ? lookupUniforms.normalizedAfterglowAndReserved.w : -1.0;
    const float3 localViewDirectionUnit = surfaceOffsetFromEyeMeters / viewDistanceMeters;
    bool mayIntersectCumulus = false;
    bool mayIntersectCirrus = false;
    checkSurfaceForegroundCloudIntersection(
        localObserverPositionMeters, surfacePointMeters, planetRadiusMeters, optics,
        mayIntersectCumulus, mayIntersectCirrus
    );
    // The 64x36x32 aerial perspective froxel volume integrates 6-band spectral air and thin high-altitude cirrus
    // continuously, while rays intersecting mountain-wrapping 3D cumulus take the exact depth-clipped per-pixel path
    // so mountain silhouettes piercing volumetric clouds stay razor crisp.
    if (!enableLunarEclipse && !mayIntersectCumulus &&
        lookupUniforms.aerialRangeAndLookupFlags.z > 0.5) {
        sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
            aerialInscatterVolume, aerialOpticalDepthVolume, lookupUniforms, clipPositionPixels, viewDistanceMeters,
            airTransmittanceOut, airInscatterOut
        );
        composeLocalValleyHeightHaze(
            surfacePointMeters, surfaceOffsetFromEyeMeters, localObserverPositionMeters, localSunDirectionUnit,
            solarLuminosityScale, planetRadiusMeters, atmospherePressureScale, optics, valleyHazeParameters,
            airTransmittanceOut, airInscatterOut, viewDistanceMeters, precomputedSurfaceRadiusMeters,
            precomputedRadialUpUnit, precomputedNormalizedEyeHeight, precomputedObserverDensity,
            terrainBounceRadianceRgb, deferNearFieldToVolumetricFog
        );
        return;
    }

    AtmosphericDualCrossingCloudInputs cloudLayers = makeEmptyDualCrossingCloudInputs();
    float3 atmosphereViewDirectionUnit = localViewDirectionUnit;
    float3 atmosphereSunDirectionUnit = localSunDirectionUnit;
    float3 atmosphereObserverPositionMeters = localObserverPositionMeters;
    EclipseGeometry atmosphereEclipseGeometry = localEclipseGeometry;
    if (mayIntersectCumulus || mayIntersectCirrus) {
        const float3 worldViewDirectionUnit = normalize(
            transformChartVectorToPlanetaryWorld(localViewDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld)
        );
        const float3 worldSunDirectionUnit = normalize(
            transformChartVectorToPlanetaryWorld(localSunDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld)
        );
        const float3 worldObserverPositionMeters =
            transformChartVectorToPlanetaryWorld(localObserverPositionMeters, chartEastWorld, chartUpWorld, chartSouthWorld);
        const EclipseGeometry worldEclipseGeometry = enableLunarEclipse
            ? transformChartEclipseGeometryToWorld(localEclipseGeometry, chartEastWorld, chartUpWorld, chartSouthWorld)
            : (EclipseGeometry)0;
        // Share the exact planetary world ray frame across clouds, cirrus, and atmospheric half-chord compositing
        // so float32 chart-to-world rounding never shifts observerProjectionMeters across s = 0.
        atmosphereViewDirectionUnit = worldViewDirectionUnit;
        atmosphereSunDirectionUnit = worldSunDirectionUnit;
        atmosphereObserverPositionMeters = worldObserverPositionMeters;
        atmosphereEclipseGeometry = worldEclipseGeometry;

        VolumetricCloudDualCrossingSample cumulusSample;
        cumulusSample.nearCrossing = makeEmptyVolumetricCloudSample();
        cumulusSample.farCrossing = cumulusSample.nearCrossing;
        VolumetricCloudDualCrossingSample midLayerSample = cumulusSample;
        if (mayIntersectCumulus) {
            const float3 worldMoonDirectionUnit = transformChartVectorToPlanetaryWorld(
                localMoonDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld
            );
            const float lunarEclipseUmbraWeight =
                saturate(lunarEclipseUmbraDepth) * smoothstep(0.0, 0.25, atmospherePressureScale);
            cumulusSample = evaluateVolumetricCloudDeck3D(
                cloudShapeVolume, cloudDetailVolume, worldViewDirectionUnit, worldSunDirectionUnit,
                solarLuminosityScale, worldMoonDirectionUnit, lunarIrradianceScale, worldObserverPositionMeters,
                planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians, optics, clipPositionPixels,
                midLayerSample, worldEclipseGeometry, enableLunarEclipse, viewDistanceMeters, lunarEclipseUmbraWeight,
                terrainBounceRadianceRgb, cloudWindDriftSeconds
            );
        }

        HighCirrusDualCrossingSample rawCirrusSample;
        rawCirrusSample.nearCrossing = makeEmptyVolumetricCloudSample();
        rawCirrusSample.farCrossing = rawCirrusSample.nearCrossing;
        if (mayIntersectCirrus) {
            rawCirrusSample = evaluateHighCirrusCloudSheet(
                worldViewDirectionUnit, worldSunDirectionUnit, solarLuminosityScale, worldObserverPositionMeters,
                planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians, optics, worldEclipseGeometry,
                enableLunarEclipse, viewDistanceMeters, cloudWindDriftSeconds
            );
        }
        const HighCirrusDualCrossingSample cirrusSample =
            mergeMidLayerAndCirrusCrossings(midLayerSample, rawCirrusSample);
        cloudLayers = buildOrderedCloudLayersFromDualCrossings(cumulusSample, cirrusSample);
    }

    airInscatterOut = evaluateAtmosphericShellRadiance(
        atmosphereViewDirectionUnit, atmosphereSunDirectionUnit, solarLuminosityScale, atmosphereObserverPositionMeters,
        planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians, optics,
        airTransmittanceOut, viewDistanceMeters, atmosphereEclipseGeometry, enableLunarEclipse, true, cloudLayers
    );
    composeLocalValleyHeightHaze(
        surfacePointMeters, surfaceOffsetFromEyeMeters, localObserverPositionMeters, localSunDirectionUnit,
        solarLuminosityScale, planetRadiusMeters, atmospherePressureScale, optics, valleyHazeParameters,
        airTransmittanceOut, airInscatterOut, viewDistanceMeters, -1.0, float3(0.0, 0.0, 0.0),
        precomputedNormalizedEyeHeight, precomputedObserverDensity, terrainBounceRadianceRgb,
        deferNearFieldToVolumetricFog
    );
}

float3 applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, Sampler3D<half4> aerialInscatterVolume,
    Sampler3D<half4> aerialOpticalDepthVolume, AtmosphereLookupSamplingUniforms lookupUniforms, float3 surfaceRadiance,
    float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters, float3 localObserverPositionMeters,
    float3 localSunDirectionUnit, float solarLuminosityScale, float3 localMoonDirectionUnit, float lunarIrradianceScale,
    float planetRadiusMeters, float densityScaleHeightMeters, float atmospherePressureScale,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, EclipseGeometry localEclipseGeometry,
    bool enableLunarEclipse, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float2 clipPositionPixels, float lunarEclipseUmbraDepth = 0.0,
    float4 valleyHazeParameters = float4(0.0, 0.0, 0.0, 0.0), float precomputedNormalizedEyeHeight = -1.0,
    float3 terrainBounceRadianceRgb = float3(0.0, 0.0, 0.0), bool deferNearFieldToVolumetricFog = false,
    float cloudWindDriftSeconds = 0.0
) {
    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    float3 airInscatter = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        cloudShapeVolume, cloudDetailVolume, aerialInscatterVolume, aerialOpticalDepthVolume, lookupUniforms,
        surfacePointMeters, surfaceOffsetFromEyeMeters, localObserverPositionMeters, localSunDirectionUnit,
        solarLuminosityScale, localMoonDirectionUnit, lunarIrradianceScale, planetRadiusMeters,
        densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians, optics, localEclipseGeometry,
        enableLunarEclipse, chartEastWorld, chartUpWorld, chartSouthWorld, clipPositionPixels,
        airTransmittance, airInscatter, lunarEclipseUmbraDepth, valleyHazeParameters, precomputedNormalizedEyeHeight,
        -1.0, -1.0, float3(0.0, 0.0, 0.0), terrainBounceRadianceRgb, deferNearFieldToVolumetricFog,
        cloudWindDriftSeconds
    );
    const half3 safeSurfaceRadiance = clampLinearRadianceToSafeHalf3(surfaceRadiance);
    const half3 safeTransmittance = half3(saturate(airTransmittance));
    const half3 safeInscatter = clampLinearRadianceToSafeHalf3(airInscatter);
    return float3(min(safeSurfaceRadiance * safeTransmittance + safeInscatter,
                      half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                            half(maximumSafeHalfFloatRadiance))));
}
