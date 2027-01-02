// Cohesive full physical volumetric fog lighting integration for Froxel Pass 1 (367 lines):
// - Dual Sun <-> Moon directional lighting (#785) with Jendersie & d'Eon (SIGGRAPH 2023) HG+Draine Mie phase (#811),
// - 1-tap Virtual Shadow Maps (#727) + 6-step SurfaceLightingClipmap horizon shadows + Beer cloud shadows (#805) +
//   Solar Eclipse disc visibility + 2-tap Band A 3D SDF arch/cave directional shadow,
// - Radiance Cascades screen-space GI (#825, Hi-Z gated) + SurfaceLightingClipmap terrain bounce & molten thermal glow
//   (#807/#735) + Aurora Borealis & Airglow 5-lobe GI (#736) + cave-occluded sky dome scatter,
// - Up to 32 dynamic local volumetric lights (Point flares/bolides/plumes, LineSegment lightning, SpotCone flashlight).
// References: Jendersie & d'Eon (2023); Hillaire (2015, 2020); Lagarde & de Rousiers (2014); Sannikov (2023-2024)
// (docs/credits.md).
#pragma once

#include "aurora-airglow/AuroraAirglowUniforms.slang"
#include "eclipse-light/SolarDiscVisibility.slang"
#include "epipolar-god-rays/EpipolarVolumetricShadows.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "volumetric-fog/VolumetricFogMedium.slang"
#include "volumetric-shadows/SampleVolumetricBeerShadowMap.slang"
#include "world/CloudShadows.slang"

// Evaluates 2-tap Band A 3D SDF directional shadow visibility so rock arches and cave entrances cast crisp light shafts.
float evaluateBandASignedDistanceDirectionalShadow(SparseSdfGridUniforms gridUniforms,
                                                   Sampler3D sparseSdfBrickAtlasTexture,
                                                   Texture3D<uint> sparseSdfIndirectionClipmapTexture,
                                                   float3 chartPointMeters, float3 lightDirectionUnit) {
    float nearDistanceMeters = 4.0;
    float midDistanceMeters = 8.0;
    float shadowVisibility = 1.0;
    if (trySampleBandASignedDistanceMeters(gridUniforms, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture,
                                           chartPointMeters + lightDirectionUnit * 2.5, nearDistanceMeters)) {
        shadowVisibility = min(shadowVisibility, smoothstep(-0.35, 0.90, nearDistanceMeters));
    }
    if (trySampleBandASignedDistanceMeters(gridUniforms, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture,
                                           chartPointMeters + lightDirectionUnit * 7.5, midDistanceMeters)) {
        shadowVisibility = min(shadowVisibility, smoothstep(-0.55, 1.80, midDistanceMeters));
    }
    return shadowVisibility;
}

// Evaluates all active local dynamic volumetric lights (point, line segment, spot cone) with Lagarde & de Rousiers
// (2014) smooth windowed inverse-square attenuation and Jendersie & d'Eon (2023) HG+Draine Mie forward phase.
float3 evaluateVolumetricFogLocalLights(VolumetricFogLocalLightReadBuffer localLightsBuffer, uint activeLocalLightCount,
                                        float3 eyeRelativePointMeters, float3 viewDirectionUnit,
                                        float localOpticalDensity) {
    if (activeLocalLightCount == 0u) {
        return float3(0.0, 0.0, 0.0);
    }
    float3 totalLightIrradianceRgb = float3(0.0, 0.0, 0.0);
    const uint clampedCount = min(activeLocalLightCount, 32u);
    [loop]
    for (uint lightIndex = 0u; lightIndex < clampedCount; ++lightIndex) {
        const VolumetricFogLocalLight light = loadVolumetricFogLocalLightFromBuffer(localLightsBuffer, lightIndex);
        const float influenceRangeMeters = light.positionStartAndRangeMeters.w;
        if (influenceRangeMeters <= 0.05) {
            continue;
        }
        float3 closestLightPointMeters = light.positionStartAndRangeMeters.xyz;
        const float lightKind = light.radianceColorAndLightKind.w;
        if (abs(lightKind - volumetricFogLocalLightKindLineSegment) < 0.25) {
            const float3 segmentVector =
                light.positionEndAndCoreRadiusMeters.xyz - light.positionStartAndRangeMeters.xyz;
            const float segmentLengthSquared = dot(segmentVector, segmentVector);
            if (segmentLengthSquared > 1.0e-5) {
                const float projectionParameter = saturate(
                    dot(eyeRelativePointMeters - light.positionStartAndRangeMeters.xyz, segmentVector) /
                    segmentLengthSquared);
                closestLightPointMeters = light.positionStartAndRangeMeters.xyz + segmentVector * projectionParameter;
            }
        }
        const float3 vectorFromLight = eyeRelativePointMeters - closestLightPointMeters;
        const float distanceSquared = dot(vectorFromLight, vectorFromLight);
        const float rangeSquared = influenceRangeMeters * influenceRangeMeters;
        if (distanceSquared >= rangeSquared) {
            continue;
        }
        const float distanceMeters = sqrt(max(distanceSquared, 1.0e-6));
        const float3 directionFromLightUnit = vectorFromLight / distanceMeters;

        float spotConeAttenuation = 1.0;
        if (abs(lightKind - volumetricFogLocalLightKindSpotCone) < 0.25) {
            const float coneCosine = dot(directionFromLightUnit, light.spotDirectionAndInnerCosine.xyz);
            const float outerCosine = light.spotOuterCosineAndScatteringParameters.x;
            const float innerCosine = max(light.spotDirectionAndInnerCosine.w, outerCosine + 1.0e-4);
            spotConeAttenuation = smoothstep(outerCosine, innerCosine, coneCosine);
            if (spotConeAttenuation <= 1.0e-4) {
                continue;
            }
        }

        const float normalizedDistanceRatio = distanceSquared / rangeSquared;
        const float smoothWindow = saturate(1.0 - normalizedDistanceRatio * normalizedDistanceRatio);
        const float coreRadiusMeters = max(light.positionEndAndCoreRadiusMeters.w, 0.15);
        const float inverseSquareAttenuation =
            (smoothWindow * smoothWindow) / (distanceSquared + coreRadiusMeters * coreRadiusMeters);
        // Scattering angle between incoming ray (-directionFromLightUnit) and view ray (-viewDirectionUnit) equals
        // dot(viewDirectionUnit, -directionFromLightUnit).
        const float cosineScatteringAngle = dot(viewDirectionUnit, -directionFromLightUnit);
        const float lightPhase = evaluateVolumetricFogPhase(
            cosineScatteringAngle, light.spotOuterCosineAndScatteringParameters.y, localOpticalDensity);
        const float volumetricGain = max(light.spotOuterCosineAndScatteringParameters.z, 0.0);
        totalLightIrradianceRgb +=
            light.radianceColorAndLightKind.xyz * (inverseSquareAttenuation * spotConeAttenuation * lightPhase * volumetricGain);
    }
    return totalLightIrradianceRgb;
}

float3 evaluateVolumetricFogInScattering(
    VisibilityCameraFrameUniforms cameraFrame, PlanetSurfaceUniforms surfaceUniforms,
    VirtualShadowMapUniforms virtualShadowMapUniforms, VolumetricFogInjectUniforms injectUniforms,
    SparseSdfGridUniforms gridUniforms, VolumetricFogMediumSample medium, float3 eyeRelativePointMeters,
    float3 viewDirectionUnit, float2 backingTextureCoordinate, float linearViewDepthMeters, float eyeDistanceMeters,
    Sampler3D sparseSdfBrickAtlasTexture, Texture3D<uint> sparseSdfIndirectionClipmapTexture,
    Sampler2D virtualShadowPhysicalAtlasTexture, VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer,
    Sampler2DArray surfaceLightingClipmapHeightTexture, Sampler2DArray surfaceLightingClipmapIndirectTexture,
    Sampler2D<half4> atmosphereDirectTransmittanceTexture, Sampler2D<half4> radianceCascadesIndirectTexture,
    Sampler2D hierarchicalDepthPyramidTexture, AuroraAmbientIrradianceReadBuffer auroraAmbientIrradianceBuffer,
    VolumetricFogLocalLightReadBuffer localLightsBuffer, VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer) {
    if (medium.extinctionPerMeter <= 1.0e-6) {
        return float3(0.0, 0.0, 0.0);
    }
    const uint activeLocalLightCount = injectUniforms.featureFlagsAndLightCount.y;
    const uint featureFlags = injectUniforms.featureFlagsAndLightCount.x;
    const bool virtualShadowActive = (featureFlags & volumetricFogFeatureFlagVirtualShadowMapActive) != 0u;
    const bool surfaceClipmapActive = (featureFlags & volumetricFogFeatureFlagSurfaceClipmapActive) != 0u;
    const bool transmittanceLookupActive = (featureFlags & volumetricFogFeatureFlagTransmittanceLookupActive) != 0u;
    const bool radianceCascadesActive = (featureFlags & volumetricFogFeatureFlagRadianceCascadesActive) != 0u;
    const bool auroraAmbientActive = (featureFlags & volumetricFogFeatureFlagAuroraAmbientActive) != 0u;
    const bool cloudShadowActive = (featureFlags & volumetricFogFeatureFlagCloudShadowActive) != 0u;
    const bool solarEclipseActive = (featureFlags & volumetricFogFeatureFlagSolarEclipseActive) != 0u;
    const bool hierarchicalDepthActive = (featureFlags & volumetricFogFeatureFlagHierarchicalDepthActive) != 0u;
    // Continuous C1 transition from lightweight clear-air scattering (<= 6e-5 / m, skips VSM/6-step horizon/GI texture
    // fetches on clear sky while keeping direct sun/moon/sky/local lights energy-conserving) to full shadowed GI.
    const float detailedLightingWeight = smoothstep(6.0e-5, 1.8e-4, medium.extinctionPerMeter);
    const bool evaluateDetailedShadowsAndGlobalIllumination = detailedLightingWeight > 1.0e-4;

    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float3 samplePointFromPlanetCenter = surfaceUniforms.localObserverAndSolarRadiusRadians.xyz + eyeRelativePointMeters;
    const float sampleRadiusMeters = max(length(samplePointFromPlanetCenter), 1.0);
    const float3 radialUpUnit = samplePointFromPlanetCenter / sampleRadiusMeters;
    const float sampleAltitudeMeters = max(sampleRadiusMeters - planetRadiusMeters, 0.0);
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float atmosphericPresence = smoothstep(0.0, 0.35, atmospherePressureScale);
    const float densityScaleHeightMeters = max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 100.0);
    const float3 anchorPointMeters = eyeRelativePointMeters + surfaceUniforms.eyeMetersAndRadius.xyz;

    float3 totalIncidentScatteringRgb = float3(0.0, 0.0, 0.0);

    // 1. Direct Sunlight + VSM (#727) + Clipmap Horizon + Cloud Shadow (#805) + Solar Eclipse + Band A SDF + HG+Draine (#811).
    const float3 rawSunDirection = surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float sunDirectionLength = length(rawSunDirection);
    const float solarLuminosityScale = max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0);
    float sunDaylightWeight = 0.0;
    float solarEclipseSkyWeight = 1.0;
    if (sunDirectionLength > 1.0e-5 && solarLuminosityScale > 1.0e-5) {
        const float3 sunDirectionUnit = rawSunDirection / sunDirectionLength;
        const float sunSineElevation = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
        sunDaylightWeight = smoothstep(-0.06, 0.22, sunSineElevation);
        if (sunSineElevation > -0.05) {
            float3 directSunTransmittanceRgb = float3(1.0, 1.0, 1.0);
            if (transmittanceLookupActive) {
                directSunTransmittanceRgb = sampleAtmosphereDirectTransmittanceLookup(
                    atmosphereDirectTransmittanceTexture, sampleAltitudeMeters, sunSineElevation,
                    planetRadiusMeters, densityScaleHeightMeters);
            }
            float sunShadowVisibility = 1.0;
            if (evaluateDetailedShadowsAndGlobalIllumination) {
                float detailedSunShadowVisibility = 1.0;
                if (virtualShadowActive) {
                    bool sampledVirtualShadowValid = false;
                    detailedSunShadowVisibility = sampleVolumetricVirtualShadowVisibility(
                        virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer,
                        anchorPointMeters, eyeDistanceMeters, sampledVirtualShadowValid);
                }
                if (surfaceClipmapActive && detailedSunShadowVisibility > 1.0e-3) {
                    const float horizonVisibility = evaluateVolumetricClipmapHorizonShadow(
                        surfaceLightingClipmapHeightTexture, surfaceUniforms.surfaceClipmap, medium.chartPointMeters.xz,
                        medium.chartPointMeters.y, radialUpUnit, sunDirectionUnit, planetRadiusMeters,
                        surfaceUniforms.localObserverAndSolarRadiusRadians.w, surfaceUniforms.maximumPlanetaryReliefMeters);
                    detailedSunShadowVisibility = min(detailedSunShadowVisibility, horizonVisibility);
                }
                if (medium.insideBandASignedDistance && detailedSunShadowVisibility > 1.0e-3) {
                    detailedSunShadowVisibility = min(
                        detailedSunShadowVisibility,
                        evaluateBandASignedDistanceDirectionalShadow(gridUniforms, sparseSdfBrickAtlasTexture,
                                                                     sparseSdfIndirectionClipmapTexture,
                                                                     medium.chartPointMeters, sunDirectionUnit));
                }
                if (detailedSunShadowVisibility > 1.0e-3) {
                    const VolumetricBeerShadowEvaluation beerCloudShadow =
                        evaluateVolumetricBeerShadowAtChartOffset(volumetricBeerShadowBuffer, eyeRelativePointMeters);
                    const float clampedBeerCoverage = saturate(beerCloudShadow.mapCoverageWeight);
                    const float analyticCloudShadow =
                        (cloudShadowActive && clampedBeerCoverage < 0.999)
                            ? evaluateSurfaceChartCloudShadow(
                                  radialUpUnit, sunDirectionUnit, surfaceUniforms.chartEastWorldAndReserved.xyz,
                                  surfaceUniforms.chartUpWorldAndReserved.xyz,
                                  surfaceUniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters,
                                  sampleAltitudeMeters, surfaceUniforms.atmosphericOptics)
                            : 1.0;
                    detailedSunShadowVisibility *=
                        lerp(analyticCloudShadow, saturate(beerCloudShadow.transmittance), clampedBeerCoverage);
                }
                sunShadowVisibility = lerp(1.0, detailedSunShadowVisibility, detailedLightingWeight);
            }
            if (solarEclipseActive) {
                const float eclipseDiscVisibility = evaluatePlanetSolarVisibility(
                    samplePointFromPlanetCenter / planetRadiusMeters, radialUpUnit,
                    surfaceUniforms.localEclipseGeometry);
                sunShadowVisibility *= eclipseDiscVisibility;
                solarEclipseSkyWeight = lerp(0.03, 1.0, eclipseDiscVisibility);
            }
            const float sunCosineAngle = dot(viewDirectionUnit, sunDirectionUnit);
            const float sunMiePhase = evaluateVolumetricFogPhase(
                sunCosineAngle, medium.dropletDiameterMicrometers, medium.extinctionPerMeter);
            const float solarIrradianceScale = solarLuminosityScale * referenceSolarIrradianceScale;
            totalIncidentScatteringRgb +=
                directSunTransmittanceRgb * (solarIrradianceScale * sunShadowVisibility * sunMiePhase);
        }
    }

    // 2. Direct Moonlight God Rays (#785) with lunar eclipse coppery-red umbra tint and HG+Draine phase.
    const float3 rawMoonDirection = surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz;
    const float moonDirectionLength = length(rawMoonDirection);
    const float lunarIrradianceScale = max(surfaceUniforms.localMoonDirectionAndIrradianceScale.w, 0.0);
    if (moonDirectionLength > 1.0e-5 && lunarIrradianceScale > 1.0e-5) {
        const float3 moonDirectionUnit = rawMoonDirection / moonDirectionLength;
        const float moonSineElevation = clamp(dot(radialUpUnit, moonDirectionUnit), -1.0, 1.0);
        if (moonSineElevation > -0.03) {
            float3 directMoonTransmittanceRgb = float3(1.0, 1.0, 1.0);
            if (transmittanceLookupActive) {
                directMoonTransmittanceRgb = sampleAtmosphereDirectTransmittanceLookup(
                    atmosphereDirectTransmittanceTexture, sampleAltitudeMeters, moonSineElevation,
                    planetRadiusMeters, densityScaleHeightMeters);
            }
            float moonShadowVisibility = smoothstep(-0.03, 0.08, moonSineElevation);
            if (evaluateDetailedShadowsAndGlobalIllumination) {
                float detailedMoonShadow = 1.0;
                if (surfaceClipmapActive) {
                    detailedMoonShadow *= evaluateVolumetricClipmapHorizonShadow(
                        surfaceLightingClipmapHeightTexture, surfaceUniforms.surfaceClipmap, medium.chartPointMeters.xz,
                        medium.chartPointMeters.y, radialUpUnit, moonDirectionUnit, planetRadiusMeters, 0.00465,
                        surfaceUniforms.maximumPlanetaryReliefMeters);
                }
                if (medium.insideBandASignedDistance && detailedMoonShadow > 1.0e-3) {
                    detailedMoonShadow = min(
                        detailedMoonShadow,
                        evaluateBandASignedDistanceDirectionalShadow(gridUniforms, sparseSdfBrickAtlasTexture,
                                                                     sparseSdfIndirectionClipmapTexture,
                                                                     medium.chartPointMeters, moonDirectionUnit));
                }
                if (cloudShadowActive && detailedMoonShadow > 1.0e-3) {
                    detailedMoonShadow *= evaluateSurfaceChartCloudShadow(
                        radialUpUnit, moonDirectionUnit, surfaceUniforms.chartEastWorldAndReserved.xyz,
                        surfaceUniforms.chartUpWorldAndReserved.xyz, surfaceUniforms.chartSouthWorldAndReserved.xyz,
                        planetRadiusMeters, sampleAltitudeMeters, surfaceUniforms.atmosphericOptics);
                }
                moonShadowVisibility *= lerp(1.0, detailedMoonShadow, detailedLightingWeight);
            }
            const float lunarEclipseUmbraDepth = saturate(surfaceUniforms.cascadeAnchorSurfacePointAndReserved.w);
            const float3 moonTintRgb =
                lerp(float3(0.76, 0.84, 1.00), float3(1.00, 0.34, 0.14), lunarEclipseUmbraDepth);
            const float moonCosineAngle = dot(viewDirectionUnit, moonDirectionUnit);
            const float moonMiePhase = evaluateVolumetricFogPhase(
                moonCosineAngle, medium.dropletDiameterMicrometers, medium.extinctionPerMeter);
            totalIncidentScatteringRgb +=
                directMoonTransmittanceRgb * moonTintRgb *
                (lunarIrradianceScale * atmosphericPi * moonShadowVisibility * moonMiePhase);
        }
    }

    // 3. Sky Dome Ambient Scatter (cave-occluded) + SurfaceLightingClipmap Terrain Bounce & Molten Lava Glow (#807/#735).
    const float3 rawSkyTintRgb =
        max(surfaceUniforms.atmosphericOptics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float peakSkyTintChannel = max(rawSkyTintRgb.x, max(rawSkyTintRgb.y, rawSkyTintRgb.z));
    const float3 skyTintRgb =
        peakSkyTintChannel > 1.0e-4 ? rawSkyTintRgb : float3(0.24, 0.30, 0.42);
    const float skyExposureWeight =
        saturate(surfaceUniforms.localWindAndShelterParameters.w * 0.5 + 0.5) * medium.caveSkyOpennessFactor;
    const float skyAmbientStrength =
        (0.085 * solarLuminosityScale * referenceSolarIrradianceOverPi * sunDaylightWeight * solarEclipseSkyWeight +
         0.065 * lunarIrradianceScale * referenceSolarIrradianceOverPi +
         0.0025 * atmosphericPresence * solarEclipseSkyWeight) *
        skyExposureWeight;
    totalIncidentScatteringRgb += skyTintRgb * (skyAmbientStrength * volumetricFogInverseFourPi * 4.0);

    if (evaluateDetailedShadowsAndGlobalIllumination && surfaceClipmapActive) {
        float selectedLayer = -1.0;
        float4 selectedMetrics = float4(0.0, 0.0, 0.0, 0.0);
        if (selectSurfaceClipmapRing(surfaceUniforms.surfaceClipmap, medium.chartPointMeters.xz, 0, selectedLayer,
                                     selectedMetrics)) {
            const float3 clipmapCoordinate = float3(medium.chartPointMeters.xz * selectedMetrics.x, selectedLayer);
            const float4 heightAndEmission = surfaceLightingClipmapHeightTexture.SampleLevel(clipmapCoordinate, 0.0);
            const float4 indirectBounce = surfaceLightingClipmapIndirectTexture.SampleLevel(clipmapCoordinate, 0.0);
            const float heightAboveClipmapMeters =
                max(medium.chartPointMeters.y - (heightAndEmission.r + selectedMetrics.z), 0.0);
            const float terrainBounceHeightDecay = exp(-heightAboveClipmapMeters / 30.0);
            const float thermalEmissionHeightDecay = exp(-heightAboveClipmapMeters / 22.0);
            totalIncidentScatteringRgb += max(indirectBounce.rgb, float3(0.0, 0.0, 0.0)) *
                                          (0.42 * detailedLightingWeight * solarEclipseSkyWeight *
                                           terrainBounceHeightDecay * volumetricFogInverseFourPi * 4.0);
            totalIncidentScatteringRgb += max(heightAndEmission.gba, float3(0.0, 0.0, 0.0)) *
                                          (0.85 * detailedLightingWeight * thermalEmissionHeightDecay *
                                           volumetricFogInverseFourPi * 4.0);
        }
    }
    if (evaluateDetailedShadowsAndGlobalIllumination) {
        const float3 terrainBounceMapRadianceRgb =
            loadVolumetricBeerShadowTerrainBounceRadiance(volumetricBeerShadowBuffer);
        if (max(terrainBounceMapRadianceRgb.x,
                max(terrainBounceMapRadianceRgb.y, terrainBounceMapRadianceRgb.z)) > 1.0e-5) {
            const float bounceHeightDecay =
                exp(-max(medium.chartPointMeters.y - medium.localGroundElevationMeters, 0.0) / 80.0);
            totalIncidentScatteringRgb += terrainBounceMapRadianceRgb *
                                          (0.28 * detailedLightingWeight * solarEclipseSkyWeight * bounceHeightDecay *
                                           volumetricFogInverseFourPi * 4.0);
        }
    }

    // 4. Radiance Cascades Screen-Space GI (#825) gated conservatively against Hi-Z depth to prevent wall bleed.
    if (evaluateDetailedShadowsAndGlobalIllumination && radianceCascadesActive) {
        bool allowScreenSpaceGlobalIllumination = true;
        if (hierarchicalDepthActive) {
            const float sampledDeviceDepth =
                hierarchicalDepthPyramidTexture.SampleLevel(backingTextureCoordinate, 1.0).r;
            if (sampledDeviceDepth > 1.0e-6) {
                const float surfaceLinearDepthMeters = convertVisibilityDepthToLinearMeters(
                    sampledDeviceDepth, cameraFrame.viewLookAndNearPlaneMeters.w,
                    cameraFrame.viewRightScaledAndFarPlaneMeters.w);
                allowScreenSpaceGlobalIllumination = linearViewDepthMeters <= surfaceLinearDepthMeters + 6.0;
            }
        }
        if (allowScreenSpaceGlobalIllumination) {
            const float3 cascadeIndirectRgb =
                max(float3(radianceCascadesIndirectTexture.SampleLevel(backingTextureCoordinate, 0.0).rgb),
                    float3(0.0, 0.0, 0.0));
            totalIncidentScatteringRgb += cascadeIndirectRgb *
                                          (0.38 * detailedLightingWeight * solarEclipseSkyWeight *
                                           volumetricFogInverseFourPi * 4.0);
        }
    }

    // 5. Aurora Borealis & Night-Sky Airglow 5-Lobe Directional GI (#736).
    if (evaluateDetailedShadowsAndGlobalIllumination && auroraAmbientActive) {
        const float3 zenithLobe = loadAuroraAmbientLobeFromBuffer(auroraAmbientIrradianceBuffer, 0u).rgb;
        const float3 positiveEastLobe = loadAuroraAmbientLobeFromBuffer(auroraAmbientIrradianceBuffer, 1u).rgb;
        const float3 negativeEastLobe = loadAuroraAmbientLobeFromBuffer(auroraAmbientIrradianceBuffer, 2u).rgb;
        const float3 positiveSouthLobe = loadAuroraAmbientLobeFromBuffer(auroraAmbientIrradianceBuffer, 3u).rgb;
        const float3 negativeSouthLobe = loadAuroraAmbientLobeFromBuffer(auroraAmbientIrradianceBuffer, 4u).rgb;
        const float3 auroraAverageIrradianceRgb =
            max((zenithLobe * 2.0 + positiveEastLobe + negativeEastLobe + positiveSouthLobe + negativeSouthLobe) *
                    (1.0 / 6.0),
                float3(0.0, 0.0, 0.0));
        totalIncidentScatteringRgb +=
            auroraAverageIrradianceRgb *
            (0.65 * detailedLightingWeight * medium.caveSkyOpennessFactor * volumetricFogInverseFourPi * 4.0);
    }

    // 6. Local Dynamic Volumetric Lights (flares, flashlight cone, incandescent bolides/plumes, lightning channels).
    totalIncidentScatteringRgb += evaluateVolumetricFogLocalLights(
        localLightsBuffer, injectUniforms.featureFlagsAndLightCount.y, eyeRelativePointMeters, viewDirectionUnit,
        medium.extinctionPerMeter);

    const float3 inScatterPerMeterRgb =
        max(totalIncidentScatteringRgb, float3(0.0, 0.0, 0.0)) * medium.scatteringAlbedoRgb * medium.extinctionPerMeter;
    return min(inScatterPerMeterRgb, float3(volumetricFogSafeMaximumHalfRadiance, volumetricFogSafeMaximumHalfRadiance,
                                            volumetricFogSafeMaximumHalfRadiance));
}
