#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "planet-surface/VolumetricPlumeMedium.slang"
#include "volumetric-shadows/SampleVolumetricBeerShadowMap.slang"
#include "world/MieScatteringPhase.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VolumetricPlumeFrameUniforms> uniforms : register(b0, space3);
Sampler2D sceneDepthTexture : register(t0, space2) : register(s0, space2);
VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer : register(t1, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<VolumetricPlumeFrameUniforms> uniforms;
[[vk::binding(0, 2)]] Sampler2D sceneDepthTexture;
[[vk::binding(1, 2)]] VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer;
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

    const float nearPlane = max(uniforms.projectionNearFarExposureReserved.x, 0.01);
    const float farPlane = max(uniforms.projectionNearFarExposureReserved.y, nearPlane + 1.0);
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
    const float atmospherePressureScale = uniforms.atmosphereLunarAndHdrOutput.x;
    const float planetRadiusMeters = max(uniforms.planetRadiusScaleHeightAndEclipseFlag.x, 1.0);
    const float densityScaleHeightMeters = max(uniforms.planetRadiusScaleHeightAndEclipseFlag.y, 1.0);
    const float solarAngularRadiusRadians = uniforms.localObserverAndSolarRadiusRadians.w;
    const float sunUpCosine = smoothstep(-0.04, 0.14, localSunDirection.y);
    const float sunIrradiance = uniforms.localSunDirectionAndIrradiance.w * sunUpCosine;
    const float phaseValue = evaluateDraineScatteringPhase(dot(rayDirectionChart, sunDirectionChart), 0.35, 0.85);
    // Strictly 1/(4*pi)-normalized Draine phase (spherical integral == 1.0) paired with referenceSolarIrradianceScale.
    const float plumePhase = lerp(atmosphericInverseFourPi, phaseValue, 0.55);
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float ambientIrradiance =
        0.030 + 0.032 * (1.0 - 0.78 * atmosphericPresence) * sunUpCosine * uniforms.localSunDirectionAndIrradiance.w;

    // Physical atmospheric solar transmittance & sky-dome irradiance at the plume midpoint (exact no-op in vacuum).
    float3 atmosphericDirectSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeIrradiance = float3(0.0, 0.0, 0.0);
    const float meanPlumeDistanceMeters = 0.5 * (marchStart + marchEnd);
    if (atmospherePressureScale > 0.0) {
        const float3 plumeMidpointOffsetMeters = rayDirectionChart * meanPlumeDistanceMeters;
        const float3 plumeMidpointMeters = uniforms.localObserverAndSolarRadiusRadians.xyz + plumeMidpointOffsetMeters;
        const float3 plumeUpUnit = normalize(plumeMidpointMeters);
        evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
            plumeMidpointMeters, plumeUpUnit, sunDirectionChart, planetRadiusMeters, densityScaleHeightMeters,
            atmospherePressureScale, solarAngularRadiusRadians, uniforms.localSunDirectionAndIrradiance.w,
            smoothstep(-0.14, 0.22, dot(plumeUpUnit, sunDirectionChart)), 1.0, 1.0, uniforms.atmosphericOptics,
            atmosphericDirectSunTransmittance, atmosphericSkyDomeIrradiance
        );
        const VolumetricBeerShadowEvaluation beerShadow =
            evaluateVolumetricBeerShadowAtChartOffset(volumetricBeerShadowBuffer, plumeMidpointOffsetMeters);
        if (beerShadow.mapCoverageWeight > 0.0) {
            // Clouds and neighboring plumes shadow this plume's direct solar scatter via the Beer Shadow Map (#805).
            atmosphericDirectSunTransmittance *= lerp(1.0, beerShadow.transmittance, 0.75 * beerShadow.mapCoverageWeight);
        }
    }

    const float3 dustAlbedo = max(input.dustAlbedoAndDensityScale.xyz, float3(0.02, 0.02, 0.02));
    const float shadowStepMeters = clamp(0.28 * input.centerAndRadiusMeters.w, 1.5, 10.0);
    const float3 shadowOffset = localSunDirection * shadowStepMeters;
    const float3 stepVector = localRayDirection * stepMeters;
    float rayDistance = marchStart + jitter * stepMeters;
    float3 samplePosition = localRayOrigin + localRayDirection * rayDistance;

    float3 accumulatedScatterRadiance = float3(0.0, 0.0, 0.0);
    float3 accumulatedEmissionRadiance = float3(0.0, 0.0, 0.0);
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
            accumulatedScatterRadiance += scatterRadiance * stepOpacityWeight;
            accumulatedEmissionRadiance += emissionRadiance * (transmittance * stepMeters);
            transmittance *= stepTransmittance;
            if (transmittance < 0.025) {
                break;
            }
        }
        rayDistance += stepMeters;
        samplePosition += stepVector;
    }

    const float alpha = saturate(1.0 - transmittance);
    const float plumeOpticalDistanceMeters =
        opticalDistanceWeightSum > 1.0e-5 ? (weightedOpticalDistanceSum / opticalDistanceWeightSum)
                                          : meanPlumeDistanceMeters;
    applyPremultipliedPlumeAtmosphericAerialPerspective(
        accumulatedScatterRadiance, accumulatedEmissionRadiance, alpha, rayDirectionChart, plumeOpticalDistanceMeters,
        uniforms.localObserverAndSolarRadiusRadians.xyz, sunDirectionChart, uniforms.localSunDirectionAndIrradiance.w,
        planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians,
        uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.planetRadiusScaleHeightAndEclipseFlag.z > 0.5
    );
    return resolvePremultipliedPlumeDisplayOutput(
        accumulatedScatterRadiance, accumulatedEmissionRadiance, alpha, uniforms.projectionNearFarExposureReserved.z,
        uniforms.atmosphereLunarAndHdrOutput.z > 0.5
    );
}
