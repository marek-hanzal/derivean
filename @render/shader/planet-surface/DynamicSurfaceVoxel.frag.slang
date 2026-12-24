#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/DielectricMicrofacetOptics.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

void accumulateBoulderDirectLight(
    float3 surfaceNormal, float3 viewDirectionUnit, float3 lightDirectionUnit, float3 incidentIrradianceOverPi,
    float rockMicrofacetAlpha, float minimumLightMicrofacetAlpha, float rockNormalReflectance,
    float rockSpecularCoherence, inout float3 directDiffuseIrradianceInOut, inout float3 directSpecularRadianceInOut
) {
    const float lightFacing = saturate(dot(surfaceNormal, lightDirectionUnit));
    if (lightFacing <= 0.0) {
        return;
    }
    const float lightFresnel =
        evaluateDielectricSchlickFresnel(lightFacing, rockNormalReflectance) * rockSpecularCoherence;
    directDiffuseIrradianceInOut += incidentIrradianceOverPi * ((1.0 - lightFresnel) * lightFacing);
    const float specularFactor = evaluateDielectricMicrofacetSpecularFactor(
        surfaceNormal, viewDirectionUnit, lightDirectionUnit, max(rockMicrofacetAlpha, minimumLightMicrofacetAlpha),
        rockNormalReflectance);
    directSpecularRadianceInOut += incidentIrradianceOverPi * (rockSpecularCoherence * atmosphericPi * specularFactor);
}

// Dual-contoured faceted 3D rock boulder shading: continuous rebase-invariant object-space 3D mineral micro-grain,
// energy-conserving rough dielectric rock Fresnel/GGX highlight, and authoritative Planck blackbody thermal emission.
[shader("fragment")]
float4 fragmentMain(DynamicSurfaceVoxelVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.surfaceNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);

    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - input.planetCenteredPosition;
    const float3 sunDirection = hasSolarDisc ? normalize(toSun) : normalize(uniforms.localSunAndCellsPerSide.xyz);

    const float horizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUp)
        : (dot(radialUp, sunDirection) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility =
        (horizonFraction > 0.0 && uniforms.regionalGeometry.y != 0u)
            ? evaluatePlanetSolarVisibility(input.planetCenteredPosition, radialUp, uniforms.localEclipseGeometry)
            : 1.0;
    const float sunFacing = saturate(dot(surfaceNormal, sunDirection));
    float directSolarVisibility = horizonFraction * solarEclipseVisibility;

    const float3 boulderWorldMeters = input.planetCenteredPosition * planetRadiusMeters;
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    if (daylightEnabled && directSolarVisibility > 0.0 && sunFacing > 0.0 && atmospherePressureScale > 0.0) {
        const float boulderAltitudeMeters = length(boulderWorldMeters) - planetRadiusMeters;
        directSolarVisibility *= evaluateSurfaceChartCloudShadow(
            radialUp, sunDirection, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, boulderAltitudeMeters,
            uniforms.atmosphericOptics);
    }

    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    if (daylightEnabled && lunarIrradianceScale > 1.0e-5) {
        const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
        if (moonDirectionLength > 1.0e-5) {
            moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
            const float moonHorizon = smoothstep(-0.02, 0.04, dot(radialUp, moonDirectionUnit));
            const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
                uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
            directMoonIrradianceOverPi = evaluateSurfaceDirectMoonIrradianceOverPi(
                boulderWorldMeters, moonDirectionUnit, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
                atmospherePressureScale, uniforms.atmosphericOptics, directLunarLightTint, moonHorizon,
                lunarIrradianceScale);
        }
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float atmosphericWhiteFloorScale =
        daylightEnabled ? lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) : 1.0;
    const float baseAmbientIrradiance = (0.022 + 0.018 * upwardFacing) * atmosphericWhiteFloorScale;
    const float daylightSkyDomeIrradiance = daylightEnabled
        ? (0.024 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x)
        : 0.0;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
        boulderWorldMeters, surfaceNormal, sunDirection, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, 1.0, 1.0, uniforms.atmosphericOptics, daylightEnabled, directSunTransmittance,
        atmosphericSkyDomeBoost);

    const float3 skyDomeIrradiance = daylightEnabled
        ? (float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost)
        : float3(baseAmbientIrradiance);
    const float3 directSolarIrradianceOverPi = daylightEnabled
        ? (directSunTransmittance *
           (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x))
        : float3(0.0, 0.0, 0.0);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    // Band-limited rebase-invariant object-space 3D mineral micro-grain (zero cube face seams or swimming).
    const uint materialSeed = asuint(input.matteAlbedoAndSeed.w);
    const uint3 seedBaseCell =
        uint3((materialSeed * 2654435761u) & 0x00FFFFFFu,
              ((materialSeed ^ 0x9E3779B9u) * 2246822519u) & 0x00FFFFFFu,
              ((materialSeed ^ 0x85EBCA6Bu) * 3266489917u) & 0x00FFFFFFu) +
        uint3(0x20000000u, 0x20000000u, 0x20000000u);
    const float objectFootprintMeters =
        max(length(ddx(input.localObjectPositionMeters)), length(ddy(input.localObjectPositionMeters)));
    const float coarseGrainWeight = 1.0 - smoothstep(0.08, 0.24, objectFootprintMeters);
    const float fineGrainWeight = 1.0 - smoothstep(0.018, 0.060, objectFootprintMeters);
    const float coarseGrainSample = coarseGrainWeight > 1.0e-3
        ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell, input.localObjectPositionMeters * 4.5)
        : 0.0;
    const float fineGrainSample = fineGrainWeight > 1.0e-3
        ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell + uint3(193u, 389u, 613u),
                                                   input.localObjectPositionMeters * 18.0)
        : 0.0;
    const float boulderToneSample = surfaceGrainHash(uint3(materialSeed, 47u, 131u)) * 2.0 - 1.0;
    const float combinedMineralGrain =
        0.55 * coarseGrainSample * coarseGrainWeight + 0.45 * fineGrainSample * fineGrainWeight;
    const float mineralAlbedoScale =
        clamp(1.0 + 0.18 * combinedMineralGrain + 0.06 * boulderToneSample, 0.78, 1.22);

    // Subtle energy-conserving rough dielectric rock Fresnel & GGX highlight on cleaved boulder facets.
    const float rockPerceptualRoughness = clamp(0.76 - 0.14 * combinedMineralGrain, 0.58, 0.90);
    const float rockMicrofacetAlpha = rockPerceptualRoughness * rockPerceptualRoughness;
    const float rockNormalReflectance = 0.032;
    const float rockSpecularCoherence = smoothstep(0.92, 0.45, rockPerceptualRoughness) * 0.45;

    float3 directDiffuseIrradiance = float3(0.0, 0.0, 0.0);
    float3 directSpecularRadiance = float3(0.0, 0.0, 0.0);
    if (daylightEnabled) {
        accumulateBoulderDirectLight(
            surfaceNormal, viewDirectionUnit, sunDirection, directSolarIrradianceOverPi, rockMicrofacetAlpha, 0.0,
            rockNormalReflectance, rockSpecularCoherence, directDiffuseIrradiance, directSpecularRadiance);
        if (lunarIrradianceScale > 1.0e-5) {
            accumulateBoulderDirectLight(
                surfaceNormal, viewDirectionUnit, moonDirectionUnit, directMoonIrradianceOverPi, rockMicrofacetAlpha,
                0.0, rockNormalReflectance, rockSpecularCoherence, directDiffuseIrradiance, directSpecularRadiance);
        }
    }
    if (flashlightSample.valid > 0.0) {
        accumulateBoulderDirectLight(
            surfaceNormal, viewDirectionUnit, flashlightSample.directionToLightUnit,
            flashlightSample.incidentIrradianceRgb, rockMicrofacetAlpha, 0.06, rockNormalReflectance,
            rockSpecularCoherence, directDiffuseIrradiance, directSpecularRadiance);
    }

    const float normalDotView = saturate(dot(surfaceNormal, viewDirectionUnit));
    const float roughFresnelView =
        evaluateDielectricRoughFresnel(normalDotView, rockPerceptualRoughness, rockNormalReflectance);
    const float skySheenWeight = roughFresnelView * (1.0 - rockPerceptualRoughness) * 0.25;
    const float3 rockAlbedo = max(input.matteAlbedoAndSeed.xyz, float3(0.0, 0.0, 0.0)) * mineralAlbedoScale;
    const float3 reflectedRadiance = (1.0 - skySheenWeight) * rockAlbedo * (skyDomeIrradiance + directDiffuseIrradiance) +
                                     directSpecularRadiance + skySheenWeight * skyDomeIrradiance;

    const float3 boulderRadiance = applySurfaceAtmosphericAerialPerspective(
        reflectedRadiance + input.emissionRadianceAndTemperature.xyz, boulderWorldMeters,
        uniforms.localObserverAndSolarRadiusRadians.xyz, uniforms.localSunAndCellsPerSide.xyz,
        uniforms.solarIrradianceAndLightingOptions.x, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics,
        uniforms.localEclipseGeometry, uniforms.regionalGeometry.y != 0u, daylightEnabled);

    return resolveSurfaceDisplayOutput(
        boulderRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5);
}
