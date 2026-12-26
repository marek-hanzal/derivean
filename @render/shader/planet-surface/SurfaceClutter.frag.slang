#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceClutterCommon.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "planet-surface/SurfaceWaterDirectLighting.slang"

// Reuse the exact fragment texture-sampler slots (0..11) and uniform slots (0..1) bound in RecordPlanetSurfaceRenderPass.
[[vk::binding(10, 2)]] Sampler2DArray surfaceDetailNormalHeightCavityArray : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Sampler2DArray surfaceDetailMaterialArray : register(t11, space2) : register(s11, space2);
[[vk::binding(7, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t9, space2) : register(s9, space2);
[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
#endif

float computeClutterDetailMipLevel(float2 derivativeX, float2 derivativeY) {
    const float maximumSquaredLength = max(dot(derivativeX, derivativeX), dot(derivativeY, derivativeY));
    return max(0.5 * log2(max(maximumSquaredLength * 262144.0, 1.0)), 0.0);
}

// Reconstructs curved-world tangent normal perturbation directly from uniform-flow screen derivatives (Schuler 2007)
// so single-plane object-space rock detail stays locked to arbitrarily quaternion-rotated boulders with zero extra
// vertex attributes and zero dynamic-branch ddx/ddy evaluations.
float3 perturbClutterMacroNormal(
    float3 macroNormalUnit, float3 viewDirectionUnit, float3 positionDerivativeX, float3 positionDerivativeY,
    float2 detailDerivativeX, float2 detailDerivativeY, float2 encodedDetailNormal, float tiltWeight
) {
    const float normalX = encodedDetailNormal.x * 2.0 - 1.0;
    const float normalY = encodedDetailNormal.y * 2.0 - 1.0;
    const float inverseNormalZ = rsqrt(max(1.0 - normalX * normalX - normalY * normalY, 0.04));
    const float2 detailSlope = float2(normalX, normalY) * (inverseNormalZ * tiltWeight);

    const float3 perpendicularY = cross(macroNormalUnit, positionDerivativeY);
    const float3 perpendicularX = cross(positionDerivativeX, macroNormalUnit);
    const float3 rawTangentU = perpendicularY * detailDerivativeX.x + perpendicularX * detailDerivativeY.x;
    const float3 rawTangentV = perpendicularY * detailDerivativeX.y + perpendicularX * detailDerivativeY.y;
    const float maximumTangentSquared = max(dot(rawTangentU, rawTangentU), dot(rawTangentV, rawTangentV));

    float3 perturbedNormalUnit = macroNormalUnit;
    if (maximumTangentSquared > 1.0e-12) {
        const float handednessSign = dot(positionDerivativeX, perpendicularY) >= 0.0 ? 1.0 : -1.0;
        const float scaleFactor = handednessSign * rsqrt(maximumTangentSquared);
        const float3 worldTilt = (rawTangentU * detailSlope.x + rawTangentV * detailSlope.y) * scaleFactor;
        const float3 tangentTilt = worldTilt - macroNormalUnit * dot(worldTilt, macroNormalUnit);
        const float tiltLength = length(tangentTilt);
        const float3 boundedTilt = tiltLength > 1.0e-5
            ? tangentTilt * (1.25 * rsqrt(1.25 * 1.25 + tiltLength * tiltLength))
            : float3(0.0, 0.0, 0.0);
        perturbedNormalUnit = normalize(macroNormalUnit + boundedTilt);
    }

    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.02) {
        perturbedNormalUnit = normalize(perturbedNormalUnit + viewDirectionUnit * (0.02 - normalDotView));
    }
    return perturbedNormalUnit;
}

// Lightweight GPU-instanced geological clutter fragment shader (2 detail texture taps/pixel, zero POM, zero secondary
// stochastic tap): crisp snow cap, moss/dust basal & ledge collar, basal contact AO skirt, clipmap horizon shadow & GI,
// dielectric GGX PBR shading, froxel aerial perspective, and AgX / linear HDR resolve.
[shader("fragment")]
float4 fragmentMain(SurfaceClutterVertexOutput input) : SV_Target {
    // Keep screen-space derivatives strictly in uniform flow before any conditional branch.
    const float3 positionDerivativeX = ddx(input.surfaceOffsetFromEyeMeters);
    const float3 positionDerivativeY = ddy(input.surfaceOffsetFromEyeMeters);
    const float3 objectDerivativeX = ddx(input.objectLocalMetersAndScale.xyz);
    const float3 objectDerivativeY = ddy(input.objectLocalMetersAndScale.xyz);

    const float3 radialUpUnit = normalize(input.planetCenteredPosition);
    const float3 macroNormalUnit = normalize(input.radialNormal);
    const float3 localNormalUnit = normalize(input.localRockNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.chartAndBasalContact.xz;
    const float surfaceElevationMeters = input.chartAndBasalContact.y;
    const float basalContactFactor = saturate(input.chartAndBasalContact.w);
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);

    const UnpackedSurfaceClutterMaterial material = unpackSurfaceClutterMaterial(input.packedMaterialSafeFloat);

    // Single dominant object-space planar projection -> strictly 2 detail Texture2DArray SampleLevel fetches.
    const float3 absoluteLocalNormal = abs(localNormalUnit);
    float2 planarCoordinateMeters;
    float2 planarDerivativeX;
    float2 planarDerivativeY;
    if (absoluteLocalNormal.y >= absoluteLocalNormal.x && absoluteLocalNormal.y >= absoluteLocalNormal.z) {
        planarCoordinateMeters = input.objectLocalMetersAndScale.xz;
        planarDerivativeX = objectDerivativeX.xz;
        planarDerivativeY = objectDerivativeY.xz;
    } else if (absoluteLocalNormal.x >= absoluteLocalNormal.z) {
        planarCoordinateMeters = input.objectLocalMetersAndScale.zy;
        planarDerivativeX = objectDerivativeX.zy;
        planarDerivativeY = objectDerivativeY.zy;
    } else {
        planarCoordinateMeters = input.objectLocalMetersAndScale.xy;
        planarDerivativeX = objectDerivativeX.xy;
        planarDerivativeY = objectDerivativeY.xy;
    }

    const float detailCyclesPerMeter = 0.55;
    const float2 detailCoordinate = planarCoordinateMeters * detailCyclesPerMeter;
    const float2 detailDerivativeX = planarDerivativeX * detailCyclesPerMeter;
    const float2 detailDerivativeY = planarDerivativeY * detailCyclesPerMeter;
    const float detailMipLevel = computeClutterDetailMipLevel(detailDerivativeX, detailDerivativeY);

    const float4 detailNormalHeightCavity =
        surfaceDetailNormalHeightCavityArray.SampleLevel(float3(detailCoordinate, material.detailLayerIndex), detailMipLevel);
    const float4 detailMaterial =
        surfaceDetailMaterialArray.SampleLevel(float3(detailCoordinate, material.detailLayerIndex), detailMipLevel);

    const float detailHeight = detailNormalHeightCavity.b;
    const float detailDistanceFade = 1.0 - smoothstep(45.0, 180.0, eyeDistanceMeters);
    const float upwardCosine = dot(macroNormalUnit, radialUpUnit);

    // Layer 0: Base fractured mineral rock with edge-wear brightening.
    float3 surfaceAlbedoRgb = max(material.mineralAlbedoRgb, float3(0.018, 0.018, 0.018)) *
                              (1.0 + 0.65 * (detailMaterial.r - 0.5));
    surfaceAlbedoRgb = lerp(surfaceAlbedoRgb, max(surfaceAlbedoRgb * 1.28, float3(0.16, 0.155, 0.15)),
                            detailMaterial.a * 0.45);
    float surfaceRoughness = clamp(0.80 + 0.36 * (detailMaterial.g - 0.5) - 0.06 * detailMaterial.a, 0.32, 0.96);
    float vegetationVelvetWeight = 0.0;
    float normalTiltWeight = 1.05 * detailDistanceFade;

    // Layer 1: Crisp moss / mineral dust collar on basal roots and upward-facing stone ledges.
    if (material.collarFraction > 0.02) {
        const float basalProximity = 1.0 - smoothstep(0.10, 0.68, basalContactFactor);
        const float upwardLedge = smoothstep(0.38, 0.78, upwardCosine);
        const float collarPlacement = max(basalProximity * 0.95, upwardLedge * (material.collarMode > 0.5 ? 0.75 : 0.65));
        const float collarSignal = material.collarFraction * collarPlacement - 0.42 + (0.50 - detailHeight) * 0.24;
        const float collarMask =
            smoothstep(-0.045, 0.045, collarSignal) * smoothstep(0.02, 0.10, material.collarFraction);
        const float3 collarBaseAlbedoRgb = material.collarMode > 0.5
            ? float3(0.052, 0.078, 0.032)
            : max(material.mineralAlbedoRgb, float3(0.02, 0.02, 0.02)) * 0.82;
        const float3 collarAlbedoRgb = collarBaseAlbedoRgb * (1.0 + 0.32 * (detailMaterial.r - 0.5));
        surfaceAlbedoRgb = lerp(surfaceAlbedoRgb, collarAlbedoRgb, collarMask);
        surfaceRoughness = lerp(surfaceRoughness, material.collarMode > 0.5 ? 0.92 : 0.88, collarMask);
        vegetationVelvetWeight = material.collarMode > 0.5 ? collarMask : 0.0;
        normalTiltWeight *= lerp(1.0, 0.78, collarMask);
    }

    // Layer 2: Crisp upward-facing snow blanket (dot(macroNormal, radialUp) > 0.50) leaving steep flanks bare stone.
    float snowMask = 0.0;
    if (material.snowCoverFraction > 0.02) {
        const float snowSlopeThreshold = lerp(0.82, 0.50, material.snowCoverFraction);
        const float snowSignal = (upwardCosine - snowSlopeThreshold) + (detailHeight - 0.50) * 0.18;
        snowMask = smoothstep(-0.04, 0.04, snowSignal) * smoothstep(0.02, 0.12, material.snowCoverFraction);
        const float3 snowAlbedoRgb = float3(0.82, 0.85, 0.90) * (1.0 + 0.18 * (detailMaterial.r - 0.5));
        surfaceAlbedoRgb = lerp(surfaceAlbedoRgb, snowAlbedoRgb, snowMask);
        surfaceRoughness = lerp(surfaceRoughness, clamp(0.50 + 0.22 * (detailMaterial.g - 0.5), 0.32, 0.72), snowMask);
        vegetationVelvetWeight *= (1.0 - snowMask);
        normalTiltWeight *= lerp(1.0, 0.65, snowMask);
    }

    // Wet mineral darkening & dielectric water-film sheen (river cobbles, wet talus, coastal stones).
    const float effectiveWetness = material.wetnessFraction * (1.0 - snowMask);
    if (effectiveWetness > 0.05) {
        surfaceAlbedoRgb *=
            lerp(1.0, 0.58, smoothstep(0.05, 0.75, effectiveWetness) * (1.0 - 0.45 * vegetationVelvetWeight));
        surfaceRoughness = lerp(surfaceRoughness, lerp(0.28, 0.50, detailHeight),
                                smoothstep(0.05, 0.80, effectiveWetness) * (1.0 - 0.80 * vegetationVelvetWeight));
    }

    // Basal contact ambient occlusion skirt grounding every boulder/cobble/pebble deeply into terrain.
    const float basalContactAmbientOcclusion = lerp(0.38, 1.0, smoothstep(0.0, 0.65, basalContactFactor));
    const float cavityAmbientOcclusion = clamp(detailNormalHeightCavity.a * basalContactAmbientOcclusion, 0.15, 1.0);

    const float3 perturbedNormalUnit = perturbClutterMacroNormal(
        macroNormalUnit, viewDirectionUnit, positionDerivativeX, positionDerivativeY, detailDerivativeX,
        detailDerivativeY, detailNormalHeightCavity.rg, normalTiltWeight);

    // Clipmap horizon shadow (3.5 m minimum start distance preventing self-shadowing), terrain AO/GI, sun/moon/sky.
    const WaterIncidentLightingState incidentLighting = evaluateWaterIncidentLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms, input.planetCenteredPosition,
        surfacePointMeters, chartPositionMeters, surfaceElevationMeters, radialUpUnit, macroNormalUnit,
        planetRadiusMeters, 3.5, true);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float exposedStoneWeight = saturate(1.0 - max(snowMask, vegetationVelvetWeight));
    const float snowCrystalSparkle =
        snowMask * detailMaterial.a * 0.45 * (1.0 - smoothstep(10.0, 26.0, eyeDistanceMeters));
    const float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        min(surfaceAlbedoRgb, float3(0.98, 0.98, 0.98)), perturbedNormalUnit, macroNormalUnit, viewDirectionUnit,
        float4(surfaceRoughness, effectiveWetness, exposedStoneWeight, snowMask), 0.35 * detailMaterial.b,
        snowCrystalSparkle, incidentLighting.diffuseSkyAndBounceIrradianceRgb, incidentLighting.sunDirectionUnit,
        incidentLighting.directSolarIrradianceOverPiRgb, incidentLighting.moonDirectionUnit,
        incidentLighting.directMoonIrradianceOverPiRgb, flashlightSample, cavityAmbientOcclusion,
        cavityAmbientOcclusion, 1.0, true, vegetationVelvetWeight);

    const float3 surfaceRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, reflectedRadiance, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, uniforms.localMoonDirectionAndIrradianceScale.w,
        planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, uniforms.solarIrradianceAndLightingOptions.z,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
        uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy, uniforms.cascadeAnchorSurfacePointAndReserved.w);

    return resolveSurfaceDisplayOutput(
        surfaceRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5);
}
