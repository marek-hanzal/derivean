// Cohesion note (331 lines): unified Pass 2 translucent fluid fragment shader combining dual-cascade JONSWAP waves,
// #724 Jeschke & Wojtan shoreline wavelets, #789 Layer A Lagrangian velocity-advected flow patches, SDF-guided river
// flow advection (Vlachos 2010), obstacle wake & bend asymmetry, estuary plumes, 3D Snell refraction, 8-band Pope & Fry
// optics, aurora reflections, 2-channel Beer Volumetric Shadow Maps (#805), Koepke whitecap/surf foam, meniscus
// feathering, and marginal sea ice.
// References: Pope & Fry (1997); Hasselmann et al. (1973); Cox & Munk (1954); Koepke (1984); Vlachos (2010);
// Jeschke & Wojtan (2018, 2020); Morel & Prieur (1977); Toksvig (2005); Perovich (1996); Chow (1959) (docs/credits.md).
#include "aurora-airglow/AuroraAirglowUniforms.slang"
#include "gpu-fluid/GpuFluidCommon.slang"
#include "gpu-fluid/GpuFluidTerrestrialFlow.slang"
#include "gpu-fluid/GpuFluidWaterFoam.slang"
#include "gpu-fluid/GpuFluidWaterLighting.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "planet-surface/SurfaceThermalCycleFluid.slang"
#include "unified-fluid/UnifiedFluidWaveNormalHelpers.slang"
#include "volumetric-fog/VolumetricFogShared.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/SurfaceWaterWaveDetail.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms : register(b1, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b2, space3);
ConstantBuffer<UnifiedFluidSamplingUniforms> unifiedFluidUniforms : register(b3, space3);
VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer : register(t16, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 3)]] ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms;
[[vk::binding(2, 3)]] ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
[[vk::binding(3, 3)]] ConstantBuffer<UnifiedFluidSamplingUniforms> unifiedFluidUniforms;
[[vk::binding(16, 2)]] VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer;
#endif

[[vk::binding(3, 2)]] Sampler3D<half4> volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D<half4> volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D oceanWaveSwellFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D oceanWaveChopFieldTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D opaqueSceneColorTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2D opaqueDepthTexture : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler3D<half4> aerialPerspectiveInscatterTexture : register(t9, space2) : register(s9, space2);
[[vk::binding(10, 2)]] Sampler3D<half4> aerialPerspectiveOpticalDepthTexture : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Sampler2D<half4> atmosphereDirectTransmittanceTexture : register(t11, space2) : register(s11, space2);
[[vk::binding(12, 2)]] Sampler2D<half4> auroraHemisphereRadianceTexture : register(t12, space2) : register(s12, space2);
[[vk::binding(13, 2)]] Sampler2D shallowWaterFlowPatchTexture : register(t13, space2) : register(s13, space2);
[[vk::binding(14, 2)]] Sampler2D shorelineWaveletFieldTexture : register(t14, space2) : register(s14, space2);
[[vk::binding(15, 2)]] Sampler3D<half4> integratedVolumetricFogTexture : register(t15, space2) : register(s15, space2);

[shader("fragment")]
half4 fragmentMain(ArchetypeFluidVertexOutput input) : SV_Target {
    const float fluidPresence = saturate(input.opticalAbsorptionAndPresence.w);
    if (fluidPresence < 0.01) {
        discard;
    }

    const float fluidDepthHintMeters = max(input.fluidStateChannels.x, 0.0);
    const float baseFluidTemperatureKelvin = input.fluidStateChannels.y;
    const float iceCoverFraction = resolveDayTimeSeasonalFluidIceCoverFraction(
        saturate(input.fluidStateChannels.w), baseFluidTemperatureKelvin, fluidDepthHintMeters,
        saturate(input.dominantWaveDirectionAndEstuary.w), max(input.crustVelocityAndBedElevation.y, 0.0), uniforms);
    const float3 vertexAbsorptionRgb = input.opticalAbsorptionAndPresence.xyz;
    const float hasVertexAbsorption =
        (vertexAbsorptionRgb.x + vertexAbsorptionRgb.y + vertexAbsorptionRgb.z) > 1.0e-5 ? 1.0 : 0.0;
    const float3 absorptionCoefficientPerMeter =
        lerp(defaultDielectricFluidAbsorptionPerMeter, vertexAbsorptionRgb, hasVertexAbsorption);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float3 radialUpUnit = surfacePointMeters / surfaceRadiusMeters;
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
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, volumetricBeerShadowBuffer, uniforms,
        planetCenteredPosition, surfacePointMeters, input.surfaceOffsetFromEyeMeters, chartPositionMeters,
        stillWaterElevationMeters, radialUpUnit, baseNormalUnit, planetRadiusMeters);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float vertexWaveExposure = saturate(input.oceanWaveDisplacementAndState.y);
    const float effectiveWaveHeightMeters = max(input.oceanWaveDisplacementAndState.z, 0.0);
    const float waveSteepnessSignal = max(input.oceanWaveDisplacementAndState.w, 0.0);
    const float baseLocalWaveExposure = vertexWaveExposure;
    float2 dominantWindChartUnit = float2(1.0, 0.0);
    const float localWaveExposure = resolveArchetypeFluidShelteredWaveExposure(
        uniforms, chartPositionMeters, stillWaterElevationMeters, baseLocalWaveExposure,
        input.dominantWaveDirectionAndEstuary.xy, dominantWindChartUnit);
    const float estuaryPlumeTurbidity = saturate(input.dominantWaveDirectionAndEstuary.z);
    const float terrestrialFluidFraction = saturate(input.dominantWaveDirectionAndEstuary.w);
    const float4 flowDynamicsChannels = saturate(input.flowDynamicsChannels);

    // Clear the legacy local-flow SWE suppression disk so GPU JONSWAP swell, chop, and capillary waves run seamlessly
    // from 0 m under the camera out to the 60 km horizon without a flat glassy ring around the observer.
    OceanWaveFieldUniforms fullRangeWaveField = uniforms.oceanWaveField;
    fullRangeWaveField.dominantWindWorldAndFadeEndMeters.w = 0.0;
    const float elapsedWaveSeconds = fullRangeWaveField.elapsedSecondsWaveHeightIceDampingAndActive.x;
    const float elapsedFlowSeconds = max(elapsedWaveSeconds, max(uniforms.solarIrradianceAndLightingOptions.y, 0.0));
    const float flowSpeedMetersPerSecond = max(input.crustVelocityAndBedElevation.y, 0.0);
    const float crustOrAerationChannel = saturate(input.crustVelocityAndBedElevation.x);
    const float baseSurfaceSlopeCosine = saturate(dot(baseNormalUnit, radialUpUnit));
    // Gate terrestrial channel-flow regime strictly by continuous terrestrialFluidFraction (plus soft offshore
    // estuary outflow plume momentum) so non-terrestrial SWE orbital/swash velocities on shallow beaches never
    // trigger river cascade whitewater or suppress authoritative SWE breaking foam.
    const float terrestrialChannelGate = saturate(max(terrestrialFluidFraction, estuaryPlumeTurbidity * 0.35));
    const float flowVelocityDrive = smoothstep(0.04, 0.42, flowSpeedMetersPerSecond) * terrestrialChannelGate;
    const float slopeChuteDrive = (1.0 - smoothstep(0.76, 0.96, baseSurfaceSlopeCosine)) * terrestrialFluidFraction;
    const float terrestrialAerationDrive =
        crustOrAerationChannel * terrestrialFluidFraction * (1.0 - smoothstep(0.02, 0.35, effectiveWaveHeightMeters));
    const float channelFlowRegimeWeight = saturate(
        max(max(flowVelocityDrive, slopeChuteDrive),
            max(terrestrialAerationDrive, max(flowDynamicsChannels.x, flowDynamicsChannels.z) * terrestrialFluidFraction)) *
        (1.0 - 0.78 * smoothstep(0.30, 0.90, localWaveExposure)));

    float unresolvedWaveSlopeVariance = 0.0015;
    float3 fluidNormalUnit = baseNormalUnit;
    if (localWaveExposure > 1.0e-4 && fullRangeWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5) {
        fluidNormalUnit = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, fullRangeWaveField, baseNormalUnit,
            radialUpUnit, viewDirectionUnit, waveSamplePointChartMeters, eyeDistanceMeters, planetRadiusMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance, localWaveExposure);
    }

    // #724 Shoreline Water Surface Wavelets: blend refracted/diffracted coastal wave slopes and depth-limited surf
    // breaking seamlessly into shallow water while strictly honoring localWaveExposure & sea-ice damping.
    float shorelineWaveletSurfBreaking = 0.0;
    const float openLiquidWaveletGate = localWaveExposure * (1.0 - smoothstep(0.18, 0.88, iceCoverFraction));
    if (openLiquidWaveletGate > 1.0e-4) {
        float waveletDomainWeight = 0.0;
        const float4 waveletSample = sampleShorelineWaveletField(
            shorelineWaveletFieldTexture, unifiedFluidUniforms, chartPositionMeters, waveletDomainWeight);
        if (waveletDomainWeight > 1.0e-4) {
            const float2 coastalWaveletSlope = waveletSample.yz * openLiquidWaveletGate;
            const float slopeSquared = dot(coastalWaveletSlope, coastalWaveletSlope);
            if (slopeSquared > 1.0e-7) {
                float3 eastTangentUnit;
                float3 southTangentUnit;
                buildSafeChartCurvedTangentBasis(radialUpUnit, eastTangentUnit, southTangentUnit);
                fluidNormalUnit = normalize(
                    fluidNormalUnit - eastTangentUnit * coastalWaveletSlope.x - southTangentUnit * coastalWaveletSlope.y);
                unresolvedWaveSlopeVariance += min(slopeSquared * 0.35, 0.08);
            }
            shorelineWaveletSurfBreaking = saturate(waveletSample.w * openLiquidWaveletGate);
        }
    }

    // #789 Layer A Lagrangian Velocity-Advected Flow Patches (zero UV stretching; active strictly when stepped).
    float shallowWaterVorticityFoam = 0.0;
    if (unifiedFluidUniforms.shallowWaterRingOriginsAndSpacing[0].w > 0.5 &&
        (unifiedFluidUniforms.featureFlagsAndParticleCounters.x & unifiedFluidFlagShallowWaterActive) != 0u) {
        float patchCoverage = 0.0;
        const float4 flowPatchSample = sampleShallowWaterClipmapAtlas(
            shallowWaterFlowPatchTexture, unifiedFluidUniforms, chartPositionMeters, patchCoverage);
        const float patchMotionMagnitude = length(flowPatchSample.xy) + flowPatchSample.z;
        if (patchCoverage > 1.0e-3 && patchMotionMagnitude > 1.0e-3) {
            const float2 advectedPatchCoordinates = (chartPositionMeters - flowPatchSample.xy) * 1.15;
            const float patchRippleEast = cos(advectedPatchCoordinates.x * 2.1 + advectedPatchCoordinates.y * 0.8);
            const float patchRippleSouth = sin(advectedPatchCoordinates.x * 0.9 - advectedPatchCoordinates.y * 2.3);
            const float rippleAmplitude =
                saturate(flowPatchSample.z * 0.14 + length(flowPatchSample.xy) * 0.015) * 0.055 * patchCoverage *
                (1.0 - smoothstep(0.18, 0.88, iceCoverFraction));
            float3 eastTangentUnit;
            float3 southTangentUnit;
            buildSafeChartCurvedTangentBasis(radialUpUnit, eastTangentUnit, southTangentUnit);
            fluidNormalUnit = normalize(
                fluidNormalUnit - eastTangentUnit * (patchRippleEast * rippleAmplitude) -
                southTangentUnit * (patchRippleSouth * rippleAmplitude));
            shallowWaterVorticityFoam = saturate(flowPatchSample.w * patchCoverage);
        }
    }

    const float metersPerVoxelCell = 1.0 / max(float(uniforms.surfaceGrid.z), 1.0);
    const float2 flowVelocityChartMetersPerSecond = dominantWindChartUnit * flowSpeedMetersPerSecond;
    const float shorelineContactFactor = 1.0 - smoothstep(0.05, 0.65, fluidDepthHintMeters);
    if (channelFlowRegimeWeight > 1.0e-3) {
        applyTerrestrialFlowCurrentNormals(
            uniforms.surfaceGrid.xy, chartPositionMeters, metersPerVoxelCell, elapsedFlowSeconds, eyeDistanceMeters,
            flowSpeedMetersPerSecond, baseSurfaceSlopeCosine, terrestrialAerationDrive, dominantWindChartUnit,
            radialUpUnit, viewDirectionUnit, fluidNormalUnit, unresolvedWaveSlopeVariance, flowDynamicsChannels.y,
            flowDynamicsChannels.w, channelFlowRegimeWeight);
    }
    applySubVoxelAtmosphericMicroCapillaryWavelets(
        uniforms.surfaceGrid.xy, chartPositionMeters, metersPerVoxelCell,
        channelFlowRegimeWeight > 0.25 ? elapsedFlowSeconds : elapsedWaveSeconds, eyeDistanceMeters,
        atmospherePressureScale, shorelineContactFactor, localWaveExposure,
        max(effectiveWaveHeightMeters, fullRangeWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y * localWaveExposure),
        dominantWindChartUnit, flowVelocityChartMetersPerSecond, radialUpUnit, viewDirectionUnit, fluidNormalUnit,
        unresolvedWaveSlopeVariance);

    const float effectiveRoughness = evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);
    const ArchetypeFluidColumnLighting columnLighting = evaluateArchetypeFluidColumnLighting(
        lighting, flashlightSample, fluidNormalUnit, radialUpUnit, viewDirectionUnit, effectiveRoughness);

    float3 skyReflectionRadiance = evaluateWaterReflectedSkyRadiance(
        surfacePointMeters, fluidNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        uniforms.solarIrradianceAndLightingOptions.x, lighting.solarEclipseVisibility, lighting.solarHorizonFraction,
        lighting.directSunTransmittanceRgb, uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale,
        lighting.lunarLightTintRgb, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, lighting.skyDomeOcclusionFactor, uniforms.atmosphericOptics,
        lighting.directMoonTransmittanceRgb);
    if (atmospherePressureScale > 0.0 && uniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.w > 1.0e-4) {
        const float3 reflectedChartDirectionUnit = normalize(reflect(-viewDirectionUnit, fluidNormalUnit));
        if (reflectedChartDirectionUnit.y > -0.05) {
            const float2 hemisphereCoordinate = encodeUpperHemisphereOctahedralCoordinate(reflectedChartDirectionUnit);
            const float3 auroraReflectionRadiance =
                float3(sanitizeHalfRadiance3(auroraHemisphereRadianceTexture.SampleLevel(hemisphereCoordinate, 0.0).rgb));
            skyReflectionRadiance += auroraReflectionRadiance * lighting.skyDomeOcclusionFactor;
        }
    }
    if (atmospherePressureScale > 0.0 && passUniforms.volumetricFogDepthDistribution.w > 1.0e-5) {
        const float3 reflectedChartDirectionUnit = normalize(reflect(-viewDirectionUnit, fluidNormalUnit));
        const float waterLinearViewDepthMeters =
            max(dot(input.surfaceOffsetFromEyeMeters, normalize(passUniforms.cameraLookChartAndReserved.xyz)), 0.25);
        skyReflectionRadiance += evaluateWaterReflectedVolumetricFog(
            integratedVolumetricFogTexture, passUniforms.volumetricFogDepthDistribution, uniforms.viewProjection,
            input.surfaceOffsetFromEyeMeters, reflectedChartDirectionUnit, waterLinearViewDepthMeters, 1.0);
    }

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
        uniforms.surfaceWeatheringAndValleyHazeParameters, uniforms.flashlightConeAndReferenceDistance.w,
        eyeDistanceMeters, surfaceRadiusMeters, radialUpUnit,
        loadVolumetricBeerShadowTerrainBounceRadiance(volumetricBeerShadowBuffer),
        (uniforms.regionalGeometry.x & 16u) != 0u, uniforms.solarIrradianceAndLightingOptions.y);

    const float3 cameraLookUnit = normalize(passUniforms.cameraLookChartAndReserved.xyz);
    const WaterRefractionResult refraction = evaluateWaterRefractionAndVolumeRadiance(
        opaqueSceneColorTexture, opaqueDepthTexture, uniforms.viewProjection,
        passUniforms.viewportOriginAndInverseDepthSize, passUniforms.viewportSizeAndOffsets.yz,
        passUniforms.projectionNearFarAndOutputFlags, cameraLookUnit, input.clipPosition.xy,
        input.surfaceOffsetFromEyeMeters, fluidNormalUnit, radialUpUnit, viewDirectionUnit, fluidDepthHintMeters,
        fluidPresence, airTransmittance, airInscatter, uniforms.cameraExposureScale,
        columnLighting.totalSubsurfaceIrradianceRgb, columnLighting.surfaceEntryTransmission,
        columnLighting.effectiveRefractedLightCosine, columnLighting.flashlightDominanceWeight,
        absorptionCoefficientPerMeter, channelFlowRegimeWeight, flowDynamicsChannels.w, estuaryPlumeTurbidity,
        flowDynamicsChannels.z, 0.0);

    const float resolvedDepthMeters = max(refraction.submergedDepthMeters, fluidDepthHintMeters);
    const float3 underwaterRadianceRgb = refraction.underwaterWaterLeavingRadianceRgb;

    const float3 waveCrestSubsurfaceRadiance = evaluateWaveCrestSubsurfaceRadiance(
        verticalWaveDisplacementMeters, effectiveWaveHeightMeters, resolvedDepthMeters, iceCoverFraction,
        absorptionCoefficientPerMeter, fluidNormalUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        lighting.directSolarIrradianceOverPiRgb, lighting.diffuseSkyAndBounceIrradianceRgb);

    const half fresnelViewHalf = half(saturate(
        evaluateWaterRoughFresnelReflectance(dot(fluidNormalUnit, viewDirectionUnit), effectiveRoughness)));
    const half3 maximumFluidRadianceHalf = half3(
        half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance));
    const half3 underwaterHalf = clampLinearRadianceToSafeHalf3(underwaterRadianceRgb + waveCrestSubsurfaceRadiance);
    const half3 skyReflectionHalf = clampLinearRadianceToSafeHalf3(skyReflectionRadiance);
    const half3 directSpecularHalf = clampLinearRadianceToSafeHalf3(columnLighting.directSpecularRadianceRgb);
    float3 preFogRadiance = float3(min(
        (half(1.0h) - fresnelViewHalf) * underwaterHalf + fresnelViewHalf * skyReflectionHalf + directSpecularHalf,
        maximumFluidRadianceHalf));

    const float combinedAerationOrSurfChannel =
        saturate(max(crustOrAerationChannel, max(shorelineWaveletSurfBreaking, shallowWaterVorticityFoam)));
    preFogRadiance = applyUnifiedTranslucentFluidFoam(
        preFogRadiance, fluidPresence, baseSurfaceSlopeCosine, flowSpeedMetersPerSecond, combinedAerationOrSurfChannel,
        channelFlowRegimeWeight, terrestrialFluidFraction, localWaveExposure, verticalWaveDisplacementMeters,
        waveSteepnessSignal, effectiveWaveHeightMeters, resolvedDepthMeters, iceCoverFraction, uniforms.surfaceGrid.xyz,
        chartPositionMeters, metersPerVoxelCell, eyeDistanceMeters, elapsedFlowSeconds, elapsedWaveSeconds,
        dominantWindChartUnit, flowVelocityChartMetersPerSecond, fluidNormalUnit, baseNormalUnit,
        lighting.sunDirectionUnit, columnLighting.airIncidentIrradianceRgb, flowDynamicsChannels);

    const float pancakeIceCoverage =
        evaluateMarginalSeaIceFloeCoverage(iceCoverFraction, uniforms.surfaceGrid.xyz, chartPositionMeters, eyeDistanceMeters);
    half3 preFogRadianceHalf = clampLinearRadianceToSafeHalf3(preFogRadiance);
    if (pancakeIceCoverage > 1.0e-3) {
        const float3 iceAlbedoRgb = float3(0.74, 0.80, 0.86);
        const float3 iceRadianceRgb = evaluateDielectricSolidSurfaceRadiance(
            iceAlbedoRgb, baseNormalUnit, baseNormalUnit, viewDirectionUnit, float4(0.26, 0.0, 0.0, iceCoverFraction),
            0.0, 0.0, lighting.diffuseSkyAndBounceIrradianceRgb, lighting.sunDirectionUnit,
            lighting.directSolarIrradianceOverPiRgb, lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPiRgb,
            flashlightSample, 1.0, 1.0, 1.0, true, 0.0);
        preFogRadianceHalf =
            lerp(preFogRadianceHalf, clampLinearRadianceToSafeHalf3(iceRadianceRgb), half(saturate(pancakeIceCoverage)));
    }

    const float fadeDepthMeters =
        (passUniforms.projectionNearFarAndOutputFlags.w > 0.5 && channelFlowRegimeWeight > 0.15)
            ? max(refraction.submergedDepthMeters, 0.0)
            : max(resolvedDepthMeters, 0.02);
    const half shorelineDepthFade = half(saturate(
        smoothstep(0.01, 0.24, fluidPresence) *
        smoothstep(0.0, lerp(0.14, 0.12, channelFlowRegimeWeight), fadeDepthMeters)));
    if (shorelineDepthFade < half(0.999h) && passUniforms.projectionNearFarAndOutputFlags.w > 0.5) {
        preFogRadianceHalf = lerp(
            clampLinearRadianceToSafeHalf3(refraction.unrefractedSeabedLinearRadianceRgb), preFogRadianceHalf,
            shorelineDepthFade);
    }

    const half3 finalSceneRadianceHalf = min(
        preFogRadianceHalf * half3(saturate(airTransmittance)) + clampLinearRadianceToSafeHalf3(airInscatter),
        maximumFluidRadianceHalf);
    return half4(resolveSurfaceDisplayOutput(
        float3(finalSceneRadianceHalf), 1.0, uniforms.cameraExposureScale,
        passUniforms.projectionNearFarAndOutputFlags.z > 0.5, input.clipPosition.xy));
}
