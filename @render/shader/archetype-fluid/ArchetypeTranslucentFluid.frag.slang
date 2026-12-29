// Cohesion note (~256 lines): per-tile Pass 2 translucent FluidChannel fragment shader combining full-range dual-cascade
// JONSWAP wave normals, sub-voxel micro-capillary sun-glint wavelets, Toksvig roughness, Fresnel atmospheric/cloud sky
// reflection, depth-safe 3D Snell refraction with Beer-Lambert Pope & Fry absorption, backlit wave-crest subsurface
// scattering, Koepke (1984) breaking whitecap & shoreline swash foam, and marginal pancake/brash sea-ice floe blending.
// References: Pope & Fry (1997); Hasselmann et al. (1973); Cox & Munk (1954); Koepke (1984);
// Morel & Prieur (1977); Toksvig (2005); Perovich (1996); Hillaire (2020) (docs/credits.md).
#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "archetype-fluid/ArchetypeFluidTerrestrialFlow.slang"
#include "archetype-fluid/ArchetypeFluidWaterFoam.slang"
#include "archetype-fluid/ArchetypeFluidWaterLighting.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/SurfaceWaterWaveDetail.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms : register(b1, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b2, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D oceanWaveSwellFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D oceanWaveChopFieldTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D opaqueSceneColorTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2D opaqueDepthTexture : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t9, space2) : register(s9, space2);
[[vk::binding(10, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t11, space2) : register(s11, space2);

[shader("fragment")]
float4 fragmentMain(ArchetypeFluidVertexOutput input) : SV_Target {
    const float fluidPresence = saturate(input.opticalAbsorptionAndPresence.w);
    if (fluidPresence < 0.01) {
        discard;
    }

    const float fluidDepthHintMeters = max(input.fluidStateChannels.x, 0.0);
    const float iceCoverFraction = saturate(input.fluidStateChannels.w);
    const float3 vertexAbsorptionRgb = input.opticalAbsorptionAndPresence.xyz;
    const float hasVertexAbsorption =
        (vertexAbsorptionRgb.x + vertexAbsorptionRgb.y + vertexAbsorptionRgb.z) > 1.0e-5 ? 1.0 : 0.0;
    const float3 absorptionCoefficientPerMeter = lerp(popeFryAbsorptionPerMeter, vertexAbsorptionRgb, hasVertexAbsorption);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float3 radialUpUnit = normalize(surfacePointMeters);
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 baseNormalUnit = normalize(input.worldCurvedNormal);
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float fluidElevationMeters = input.materialCoordinatesMeters.y;
    const float verticalWaveDisplacementMeters = input.oceanWaveDisplacementAndState.x;
    const float stillWaterElevationMeters = fluidElevationMeters - verticalWaveDisplacementMeters;
    const float eyeDistanceMeters = max(length(input.surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;

    // Derive undisplaced still-water chart point directly along radialUpUnit without repeating gnomonic projection.
    const float3 waveSamplePointChartMeters =
        (surfacePointMeters - radialUpUnit * verticalWaveDisplacementMeters) - float3(0.0, planetRadiusMeters, 0.0);

    const ArchetypeFluidIncidentLighting lighting = evaluateArchetypeFluidIncidentLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms, planetCenteredPosition,
        surfacePointMeters, chartPositionMeters, stillWaterElevationMeters, radialUpUnit, baseNormalUnit, planetRadiusMeters);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float vertexWaveExposure = saturate(input.oceanWaveDisplacementAndState.y);
    const float effectiveWaveHeightMeters = max(input.oceanWaveDisplacementAndState.z, 0.0);
    const float waveSteepnessSignal = max(input.oceanWaveDisplacementAndState.w, 0.0);
    const float baseLocalWaveExposure =
        max(vertexWaveExposure, smoothstep(0.05, 1.40, fluidDepthHintMeters) * (1.0 - 0.85 * iceCoverFraction) *
                                    smoothstep(0.01, 0.15, effectiveWaveHeightMeters));
    float2 dominantWindChartUnit = float2(1.0, 0.0);
    const float localWaveExposure = resolveArchetypeFluidShelteredWaveExposure(
        uniforms, chartPositionMeters, stillWaterElevationMeters, baseLocalWaveExposure,
        input.dominantWaveDirectionChart, dominantWindChartUnit);

    // Clear the legacy local-flow SWE suppression disk so GPU JONSWAP swell, chop, and capillary waves run seamlessly
    // from 0 m under the camera out to the 60 km horizon without a flat glassy ring around the observer.
    OceanWaveFieldUniforms fullRangeWaveField = uniforms.oceanWaveField;
    fullRangeWaveField.dominantWindWorldAndFadeEndMeters.w = 0.0;
    const float elapsedWaveSeconds = fullRangeWaveField.elapsedSecondsWaveHeightIceDampingAndActive.x;
    const float elapsedFlowSeconds = max(elapsedWaveSeconds, max(uniforms.solarIrradianceAndLightingOptions.y, 0.0));
    const float flowSpeedMetersPerSecond = max(input.crustVelocityAndBedElevation.y, 0.0);
    const float terrestrialAerationHint = saturate(input.crustVelocityAndBedElevation.x);
    const float baseSurfaceSlopeCosine = saturate(dot(baseNormalUnit, radialUpUnit));
    const bool isTerrestrialChannelFlow =
        (effectiveWaveHeightMeters <= 1.0e-4) &&
        (flowSpeedMetersPerSecond > 0.04 || terrestrialAerationHint > 1.0e-3 || baseSurfaceSlopeCosine < 0.96);

    float unresolvedWaveSlopeVariance = 0.0015;
    float3 fluidNormalUnit = baseNormalUnit;
    if (localWaveExposure > 1.0e-4 && fullRangeWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5) {
        fluidNormalUnit = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, fullRangeWaveField, baseNormalUnit,
            radialUpUnit, viewDirectionUnit, waveSamplePointChartMeters, eyeDistanceMeters, planetRadiusMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance, localWaveExposure);
    }

    const float metersPerVoxelCell = 1.0 / max(float(uniforms.surfaceGrid.z), 1.0);
    const float2 flowVelocityChartMetersPerSecond = dominantWindChartUnit * flowSpeedMetersPerSecond;
    const float shorelineContactFactor = 1.0 - smoothstep(0.05, 0.65, fluidDepthHintMeters);
    if (isTerrestrialChannelFlow) {
        applyTerrestrialFlowCurrentNormals(
            uniforms.surfaceGrid.xy, chartPositionMeters, metersPerVoxelCell, elapsedFlowSeconds, eyeDistanceMeters,
            flowSpeedMetersPerSecond, baseSurfaceSlopeCosine, terrestrialAerationHint, dominantWindChartUnit,
            radialUpUnit, viewDirectionUnit, fluidNormalUnit, unresolvedWaveSlopeVariance);
    }
    applySubVoxelAtmosphericMicroCapillaryWavelets(
        uniforms.surfaceGrid.xy, chartPositionMeters, metersPerVoxelCell,
        isTerrestrialChannelFlow ? elapsedFlowSeconds : elapsedWaveSeconds, eyeDistanceMeters,
        atmospherePressureScale, shorelineContactFactor, localWaveExposure,
        max(effectiveWaveHeightMeters, fullRangeWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y * localWaveExposure),
        dominantWindChartUnit, flowVelocityChartMetersPerSecond, radialUpUnit, viewDirectionUnit, fluidNormalUnit,
        unresolvedWaveSlopeVariance);

    const float effectiveRoughness = evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);
    const ArchetypeFluidColumnLighting columnLighting = evaluateArchetypeFluidColumnLighting(
        lighting, flashlightSample, fluidNormalUnit, radialUpUnit, viewDirectionUnit, effectiveRoughness);

    const float3 skyReflectionRadiance = evaluateWaterReflectedSkyRadiance(
        surfacePointMeters, fluidNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        uniforms.solarIrradianceAndLightingOptions.x, lighting.solarEclipseVisibility, lighting.solarHorizonFraction,
        lighting.directSunTransmittanceRgb, uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale,
        lighting.lunarLightTintRgb, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, lighting.skyDomeOcclusionFactor, uniforms.atmosphericOptics,
        lighting.directMoonTransmittanceRgb);

    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    float3 airInscatter = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
        airTransmittance, airInscatter, uniforms.cascadeAnchorSurfacePointAndReserved.w,
        uniforms.surfaceWeatheringAndValleyHazeParameters, uniforms.flashlightConeAndReferenceDistance.w);

    const float3 cameraLookUnit = normalize(passUniforms.cameraLookChartAndReserved.xyz);
    const WaterRefractionResult refraction = evaluateWaterRefractionAndVolumeRadiance(
        opaqueSceneColorTexture, opaqueDepthTexture, uniforms.viewProjection,
        passUniforms.viewportOriginAndInverseDepthSize, passUniforms.viewportSizeAndOffsets.yz,
        passUniforms.projectionNearFarAndOutputFlags, cameraLookUnit, input.clipPosition.xy,
        input.surfaceOffsetFromEyeMeters, fluidNormalUnit, radialUpUnit, viewDirectionUnit, fluidDepthHintMeters,
        fluidPresence, airTransmittance, airInscatter, uniforms.cameraExposureScale,
        columnLighting.totalSubsurfaceIrradianceRgb, columnLighting.surfaceEntryTransmission,
        columnLighting.effectiveRefractedLightCosine, columnLighting.flashlightDominanceWeight, 0.0);

    const float resolvedDepthMeters = max(refraction.submergedDepthMeters, fluidDepthHintMeters);
    const float customSpectrumWeight =
        hasVertexAbsorption * smoothstep(1.0e-3, 1.5e-2, length(absorptionCoefficientPerMeter - popeFryAbsorptionPerMeter));
    float3 underwaterRadianceRgb = refraction.underwaterWaterLeavingRadianceRgb;
    if (customSpectrumWeight > 1.0e-3) {
        const float3 customRadiativeColumn = evaluateCustomSpectrumWaterColumnRadiance(
            resolvedDepthMeters, absorptionCoefficientPerMeter, fluidNormalUnit, viewDirectionUnit,
            columnLighting.effectiveRefractedLightCosine, columnLighting.surfaceEntryTransmission,
            refraction.unrefractedSeabedLinearRadianceRgb, columnLighting.totalSubsurfaceIrradianceRgb,
            isTerrestrialChannelFlow);
        underwaterRadianceRgb = lerp(underwaterRadianceRgb, customRadiativeColumn, customSpectrumWeight);
    }

    const float3 waveCrestSubsurfaceRadiance = evaluateWaveCrestSubsurfaceRadiance(
        verticalWaveDisplacementMeters, effectiveWaveHeightMeters, resolvedDepthMeters, iceCoverFraction,
        absorptionCoefficientPerMeter, fluidNormalUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        lighting.directSolarIrradianceOverPiRgb, lighting.diffuseSkyAndBounceIrradianceRgb);

    const float fresnelView = evaluateWaterRoughFresnelReflectance(dot(fluidNormalUnit, viewDirectionUnit), effectiveRoughness);
    float3 preFogRadiance =
        (1.0 - fresnelView) * (underwaterRadianceRgb + waveCrestSubsurfaceRadiance) +
        fresnelView * skyReflectionRadiance + columnLighting.directSpecularRadianceRgb;

    if (isTerrestrialChannelFlow) {
        const TerrestrialWhitewaterSample whitewater = evaluateTerrestrialCascadeWhitewater(
            fluidPresence, baseSurfaceSlopeCosine, flowSpeedMetersPerSecond, terrestrialAerationHint,
            uniforms.surfaceGrid.xyz, chartPositionMeters, metersPerVoxelCell, eyeDistanceMeters, elapsedFlowSeconds,
            dominantWindChartUnit);
        if (whitewater.foamCoverage > 1.0e-4) {
            const float foamDirectionalModulation = 0.78 + 0.22 * saturate(dot(fluidNormalUnit, lighting.sunDirectionUnit));
            preFogRadiance = lerp(
                preFogRadiance,
                whitewater.foamAlbedoRgb * columnLighting.airIncidentIrradianceRgb * foamDirectionalModulation,
                whitewater.foamCoverage);
        }
    } else {
        const float normalCosine = saturate(dot(fluidNormalUnit, baseNormalUnit));
        const float resolvedNormalTilt = sqrt(max(1.0 - normalCosine * normalCosine, 0.0));
        const float breakingWhitecapFraction = evaluateFluidBreakingWhitecapFraction(
            verticalWaveDisplacementMeters, waveSteepnessSignal, resolvedNormalTilt, effectiveWaveHeightMeters,
            resolvedDepthMeters, localWaveExposure, iceCoverFraction, elapsedWaveSeconds, chartPositionMeters,
            dominantWindChartUnit);
        if (breakingWhitecapFraction > 1.0e-4) {
            const float2 foamAdvectionVelocity =
                length(flowVelocityChartMetersPerSecond) > 0.08
                    ? flowVelocityChartMetersPerSecond
                    : (dominantWindChartUnit * clamp(0.28 * effectiveWaveHeightMeters, 0.0, 0.90));
            const float totalFoamCoverage = evaluateArchetypeFluidCellularFoamCoverage(
                breakingWhitecapFraction, uniforms.surfaceGrid.xyz, chartPositionMeters, metersPerVoxelCell,
                eyeDistanceMeters, elapsedWaveSeconds, foamAdvectionVelocity);
            if (totalFoamCoverage > 1.0e-4) {
                const float waveNormalDirectionalModulation =
                    0.72 + 0.28 * saturate(dot(fluidNormalUnit, lighting.sunDirectionUnit));
                preFogRadiance = lerp(
                    preFogRadiance,
                    fluidKoepkeWhitecapFoamAlbedoRgb * columnLighting.airIncidentIrradianceRgb *
                        waveNormalDirectionalModulation,
                    totalFoamCoverage);
            }
        }
    }

    const float pancakeIceCoverage =
        evaluateMarginalSeaIceFloeCoverage(iceCoverFraction, uniforms.surfaceGrid.xyz, chartPositionMeters, eyeDistanceMeters);
    if (pancakeIceCoverage > 1.0e-3) {
        const float3 iceAlbedoRgb = float3(0.74, 0.80, 0.86);
        const float3 iceRadianceRgb = evaluateDielectricSolidSurfaceRadiance(
            iceAlbedoRgb, baseNormalUnit, baseNormalUnit, viewDirectionUnit, float4(0.26, 0.0, 0.0, iceCoverFraction),
            0.0, 0.0, lighting.diffuseSkyAndBounceIrradianceRgb, lighting.sunDirectionUnit,
            lighting.directSolarIrradianceOverPiRgb, lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPiRgb,
            flashlightSample, 1.0, 1.0, 1.0, true, 0.0);
        preFogRadiance = lerp(preFogRadiance, iceRadianceRgb, pancakeIceCoverage);
    }

    const float fadeDepthMeters =
        (isTerrestrialChannelFlow && passUniforms.projectionNearFarAndOutputFlags.w > 0.5)
            ? max(refraction.submergedDepthMeters, 0.0)
            : max(resolvedDepthMeters, 0.02);
    const float shorelineDepthFade =
        saturate(fluidPresence * smoothstep(0.0, isTerrestrialChannelFlow ? 0.10 : 0.14, fadeDepthMeters));
    if (shorelineDepthFade < 0.999 && passUniforms.projectionNearFarAndOutputFlags.w > 0.5) {
        preFogRadiance = lerp(refraction.unrefractedSeabedLinearRadianceRgb, preFogRadiance, shorelineDepthFade);
    }

    const float3 finalSceneRadiance = preFogRadiance * airTransmittance + airInscatter;
    return resolveSurfaceDisplayOutput(
        finalSceneRadiance, 1.0, uniforms.cameraExposureScale, passUniforms.projectionNearFarAndOutputFlags.z > 0.5);
}
