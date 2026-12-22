#include "planet-surface/VolumetricPlumeMedium.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/PhysicalBlackbodyCommon.slang"
#include "world/SkyAtmosphericShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VolumetricPlumeFrameUniforms> uniforms : register(b0, space3);
Sampler2D sceneDepthTexture : register(t0, space2) : register(s0, space2);
#else
ConstantBuffer<VolumetricPlumeFrameUniforms> uniforms;
Sampler2D sceneDepthTexture;
#endif

[shader("fragment")]
float4 fragmentMain(VolumetricPlumeVertexOutput input) : SV_Target {
    const float3 rayDirectionChart = normalize(input.eyeRelativePositionMeters);
    const float3 localEast = normalize(input.localEastAndHeightMeters.xyz);
    const float3 localUp = normalize(input.localUpAndAgeSeconds.xyz);
    const float3 localSouth = normalize(input.localSouthAndLifetimeSeconds.xyz);

    const float3 toOriginChart = -input.centerAndRadiusMeters.xyz;
    const float3 localRayOrigin =
        float3(dot(toOriginChart, localEast), dot(toOriginChart, localUp), dot(toOriginChart, localSouth));
    const float3 localRayDirection =
        float3(dot(rayDirectionChart, localEast), dot(rayDirectionChart, localUp), dot(rayDirectionChart, localSouth));

    float3 boxMinimumMeters = float3(0.0, 0.0, 0.0);
    float3 boxMaximumMeters = float3(0.0, 0.0, 0.0);
    computeVolumetricPlumeLocalBoxBounds(input.kindAndSeed.x, input.centerAndRadiusMeters.w,
                                         input.localEastAndHeightMeters.w, input.localUpAndAgeSeconds.w,
                                         input.localSouthAndLifetimeSeconds.w, boxMinimumMeters, boxMaximumMeters);

    const float3 safeInverseDirection = float3(
        abs(localRayDirection.x) > 1.0e-6 ? (1.0 / localRayDirection.x) : 1.0e6,
        abs(localRayDirection.y) > 1.0e-6 ? (1.0 / localRayDirection.y) : 1.0e6,
        abs(localRayDirection.z) > 1.0e-6 ? (1.0 / localRayDirection.z) : 1.0e6);
    const float3 slabFirst = (boxMinimumMeters - localRayOrigin) * safeInverseDirection;
    const float3 slabSecond = (boxMaximumMeters - localRayOrigin) * safeInverseDirection;
    const float3 slabNear = min(slabFirst, slabSecond);
    const float3 slabFar = max(slabFirst, slabSecond);
    const float boxEnter = max(max(slabNear.x, slabNear.y), slabNear.z);
    const float boxExit = min(min(slabFar.x, slabFar.y), slabFar.z);

    const float nearPlane = max(uniforms.projectionNearFarExposureDaylight.x, 0.01);
    const float farPlane = max(uniforms.projectionNearFarExposureDaylight.y, nearPlane + 1.0);
    const float2 depthCoordinate =
        clamp(input.clipPosition.xy * uniforms.depthViewportOriginAndInverseSize.zw, float2(0.0, 0.0), float2(1.0, 1.0));
    const float sceneDepthReversedZ = sceneDepthTexture.SampleLevel(depthCoordinate, 0.0).r;
    const float linearViewDepth =
        (farPlane * nearPlane) / max(nearPlane + sceneDepthReversedZ * (farPlane - nearPlane), 1.0e-6);
    const float rayLookCosine = max(dot(rayDirectionChart, normalize(uniforms.cameraLookAndReserved.xyz)), 1.0e-4);
    const float sceneRayDistanceMeters = linearViewDepth / rayLookCosine;

    const float marchStart = max(boxEnter, nearPlane);
    const float marchEnd = min(boxExit, sceneRayDistanceMeters);
    if (marchEnd <= marchStart + 1.0e-3) {
        discard;
    }

    const int stepCount = 12;
    const float stepMeters = (marchEnd - marchStart) / float(stepCount);
    const float jitter = evaluateInterleavedGradientNoise(input.clipPosition.xy);
    const float softFadeMeters = clamp(0.10 * input.centerAndRadiusMeters.w, 0.35, 2.5);
    const float seedOffset = float(input.kindAndSeed.y & 65535u) * 0.00071;
    const PlumeEvaluationParameters parameters = preparePlumeEvaluationParameters(
        input.kindAndSeed.x, input.centerAndRadiusMeters.w, input.localEastAndHeightMeters.w,
        input.localUpAndAgeSeconds.w, input.localSouthAndLifetimeSeconds.w, input.thermalGravityAndAtmosphere.x,
        input.thermalGravityAndAtmosphere.y, input.thermalGravityAndAtmosphere.z,
        input.thermalGravityAndAtmosphere.w, input.dustAlbedoAndDensityScale.w, seedOffset, boxMaximumMeters);

    const float3 sunDirectionChart = normalize(uniforms.localSunDirectionAndIrradiance.xyz);
    const float3 localSunDirection =
        float3(dot(sunDirectionChart, localEast), dot(sunDirectionChart, localUp), dot(sunDirectionChart, localSouth));
    const bool daylightEnabled = uniforms.projectionNearFarExposureDaylight.w > 0.5;
    const float atmospherePressureScale = uniforms.atmosphereLunarAndHdrOutput.x;
    const float planetRadiusMeters = max(uniforms.planetRadiusScaleHeightAndEclipseFlag.x, 1.0);
    const float densityScaleHeightMeters = max(uniforms.planetRadiusScaleHeightAndEclipseFlag.y, 1.0);
    const float solarAngularRadiusRadians = uniforms.localObserverAndSolarRadiusRadians.w;
    const float sunUpCosine = smoothstep(-0.04, 0.14, localSunDirection.y);
    const float sunIrradiance = daylightEnabled ? (uniforms.localSunDirectionAndIrradiance.w * sunUpCosine) : 0.0;
    const float phaseValue = evaluateHenyeyGreensteinPhase(dot(rayDirectionChart, sunDirectionChart), 0.35);
    // Strictly 1/(4*pi)-normalized phase (spherical integral == 1.0) paired with referenceSolarIrradianceScale.
    const float plumePhase = lerp(atmosphericInverseFourPi, phaseValue, 0.55);
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float ambientIrradiance =
        0.030 + (daylightEnabled
                     ? 0.032 * (1.0 - 0.78 * atmosphericPresence) * sunUpCosine * uniforms.localSunDirectionAndIrradiance.w
                     : 0.0);

    // Physical atmospheric solar transmittance & sky-dome irradiance at the plume midpoint (exact no-op in vacuum).
    float3 atmosphericDirectSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeIrradiance = float3(0.0, 0.0, 0.0);
    const float meanPlumeDistanceMeters = 0.5 * (marchStart + marchEnd);
    if (daylightEnabled && atmospherePressureScale > 0.0) {
        const float3 plumeMidpointMeters =
            uniforms.localObserverAndSolarRadiusRadians.xyz + rayDirectionChart * meanPlumeDistanceMeters;
        const float3 plumeUpUnit = normalize(plumeMidpointMeters);
        float3 skyDomeTint = float3(0.0, 0.0, 0.0);
        evaluateSurfaceAtmosphericLighting(
            plumeMidpointMeters, plumeUpUnit, sunDirectionChart, planetRadiusMeters,
            densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians,
            uniforms.atmosphericOptics, 1.0, atmosphericDirectSunTransmittance, skyDomeTint
        );
        const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(plumeUpUnit, sunDirectionChart));
        const float3 thermalSkyDomeAmbient =
            max(uniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0)) *
            (0.18 * saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w));
        atmosphericSkyDomeIrradiance =
            skyDomeTint * (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w *
                           solarElevationFactor * uniforms.localSunDirectionAndIrradiance.w) +
            thermalSkyDomeAmbient;
    }

    const float3 dustAlbedo = max(input.dustAlbedoAndDensityScale.xyz, float3(0.02, 0.02, 0.02));
    const float shadowStepMeters = clamp(0.28 * input.centerAndRadiusMeters.w, 1.5, 10.0);
    const float3 shadowOffset = localSunDirection * shadowStepMeters;
    const float3 stepVector = localRayDirection * stepMeters;
    float rayDistance = marchStart + jitter * stepMeters;
    float3 samplePosition = localRayOrigin + localRayDirection * rayDistance;

    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float transmittance = 1.0;
    float weightedOpticalDistanceSum = 0.0;
    float opticalDistanceWeightSum = 0.0;

    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const float softDepth = saturate((sceneRayDistanceMeters - rayDistance) / softFadeMeters);
        const PlumeMediumSample medium = evaluatePlumeMediumAtLocalPoint(samplePosition, parameters, true);

        const float extinction = medium.dustExtinctionPerMeter * softDepth;
        const float3 emissionRadiance = medium.emissionRadiance * softDepth;
        if (extinction > 1.0e-5 || dot(emissionRadiance, float3(1.0, 1.0, 1.0)) > 1.0e-5) {
            float directSolarScatter = 0.0;
            if (sunIrradiance > 1.0e-4) {
                float shadowOpticalDepth = 0.0;
                if (extinction > 2.0e-3) {
                    const PlumeMediumSample shadowSample =
                        evaluatePlumeMediumAtLocalPoint(samplePosition + shadowOffset, parameters, false);
                    shadowOpticalDepth = max(shadowSample.dustExtinctionPerMeter * shadowStepMeters * 1.35, 0.0);
                }
                const float sunTransmittance = exp(-shadowOpticalDepth);
                // Conservative bounded internal diffuse multiple-scattering fill (<= 0.45 * E_sun / pi * selfShadow),
                // gated by local plume optical depth so optically thin plumes obey exact 1/(4*pi) conservation as tau -> 0.
                const float multipleScatterSelfShadow = exp(-0.35 * shadowOpticalDepth);
                const float multipleScatterOpticalDepth =
                    max(extinction * (2.5 * shadowStepMeters) + shadowOpticalDepth, 0.0);
                const float multipleScatterWeight = 1.0 - exp(-multipleScatterOpticalDepth);
                directSolarScatter =
                    (referenceSolarIrradianceScale * plumePhase * sunTransmittance +
                     0.45 * referenceSolarIrradianceOverPi * multipleScatterSelfShadow * multipleScatterWeight) *
                    sunIrradiance;
            }

            const float3 scatterRadiance = dustAlbedo * (
                float3(ambientIrradiance, ambientIrradiance, ambientIrradiance) +
                atmosphericSkyDomeIrradiance +
                atmosphericDirectSunTransmittance * directSolarScatter
            );
            const float segmentOpticalDepth = max(extinction * stepMeters, 0.0);
            const float stepTransmittance = exp(-segmentOpticalDepth);
            const float stepOpacityWeight = transmittance * (1.0 - stepTransmittance);
            const float emissionWeight =
                transmittance * dot(emissionRadiance, float3(0.2126, 0.7152, 0.0722)) * stepMeters;
            const float centroidWeight = stepOpacityWeight + emissionWeight;
            weightedOpticalDistanceSum += centroidWeight * rayDistance;
            opticalDistanceWeightSum += centroidWeight;
            accumulatedRadiance +=
                transmittance * (scatterRadiance * (1.0 - stepTransmittance) + emissionRadiance * stepMeters);
            transmittance *= stepTransmittance;
            if (transmittance < 0.025) {
                break;
            }
        }
        rayDistance += stepMeters;
        samplePosition += stepVector;
    }

    const float alpha = saturate(1.0 - transmittance);
    // Physical atmospheric aerial perspective for premultiplied blending (C_src = L_plume * T_air + alpha * L_inscatter),
    // strictly 0.0 / identity in vacuum (atmospherePressureScale <= 0.0).
    if (daylightEnabled && atmospherePressureScale > 0.0 &&
        (alpha > 1.0e-5 || max(accumulatedRadiance.x, max(accumulatedRadiance.y, accumulatedRadiance.z)) > 1.0e-6)) {
        const float plumeOpticalDistanceMeters =
            opticalDistanceWeightSum > 1.0e-5 ? (weightedOpticalDistanceSum / opticalDistanceWeightSum)
                                              : meanPlumeDistanceMeters;
        if (plumeOpticalDistanceMeters > 1.0e-3) {
            float3 airTransmittance = float3(1.0, 1.0, 1.0);
            const float3 airInscatter = evaluateAtmosphericShellRadiance(
                rayDirectionChart,
                sunDirectionChart,
                uniforms.localSunDirectionAndIrradiance.w,
                uniforms.localObserverAndSolarRadiusRadians.xyz,
                planetRadiusMeters,
                densityScaleHeightMeters,
                atmospherePressureScale,
                solarAngularRadiusRadians,
                uniforms.atmosphericOptics,
                airTransmittance,
                plumeOpticalDistanceMeters,
                uniforms.localEclipseGeometry,
                uniforms.planetRadiusScaleHeightAndEclipseFlag.z > 0.5
            );
            accumulatedRadiance = accumulatedRadiance * airTransmittance + alpha * airInscatter;
        }
    }
    const float exposure =
        uniforms.projectionNearFarExposureDaylight.z > 0.0 ? uniforms.projectionNearFarExposureDaylight.z : 0.94;
    if (uniforms.atmosphereLunarAndHdrOutput.z > 0.5) {
        const float3 exposed = max(accumulatedRadiance * exposure, float3(0.0, 0.0, 0.0));
        return float4(min(exposed, float3(65000.0, 65000.0, 65000.0)), alpha);
    }
    const float3 displayLinear = applyAgxToneMapping(accumulatedRadiance, exposure);
    return float4(encodeLinearToSrgb(displayLinear), alpha);
}
