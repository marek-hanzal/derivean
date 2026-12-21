#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[shader("fragment")]
float4 fragmentMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 observerUpDirection = length(uniforms.observerPositionMeters.xyz) > 0.0 ?
        normalize(uniforms.observerPositionMeters.xyz) : float3(0.0);
    const float sunHeightAboveHorizonRadians = evaluateSunHeightAbovePlanetLimbRadians(
        uniforms.observerPositionMeters.xyz,
        uniforms.atmosphericShellParameters.z,
        uniforms.layout.sunDirectionAndIrradianceScale.xyz);

    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    float3 totalInscatter = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale > 0.0) {
        const float3 viewDirectionUnit = normalize(input.worldRay);
        const float3 sunDirectionUnit = uniforms.layout.sunDirectionAndIrradianceScale.xyz;
        const float solarLuminosityScale = uniforms.layout.sunDirectionAndIrradianceScale.w;
        const float3 observerPositionMeters = uniforms.observerPositionMeters.xyz;
        const float densityScaleHeightMeters = uniforms.atmosphericShellParameters.y;
        const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
        const float solarAngularRadiusRadians = asin(clamp(uniforms.layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
        const bool enableLunarEclipse = uniforms.layout.solarDiscAndEclipseModes.w > 0.5;

        const VolumetricCloudSample cloudSample = evaluateVolumetricCloudDeck3D(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
            densityScaleHeightMeters, solarAngularRadiusRadians, uniforms.atmosphericOptics, input.clipPosition.xy,
            uniforms.layout.eclipseGeometry, enableLunarEclipse
        );

        if (cloudSample.hitCloudDeck) {
            const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * densityScaleHeightMeters;
            const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
            const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
            const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);
            const float atmosphereDiscriminant = atmosphereRadiusMeters * atmosphereRadiusMeters - impactDistanceSquared;
            if (atmosphereDiscriminant > 0.0) {
                const float atmosphereHalfChordMeters = sqrt(atmosphereDiscriminant);
                const float startMeters = max(observerProjectionMeters, -atmosphereHalfChordMeters);
                float endMeters = atmosphereHalfChordMeters;
                const float surfaceDiscriminant = planetRadiusMeters * planetRadiusMeters - impactDistanceSquared;
                if (observerProjectionMeters < 0.0 && surfaceDiscriminant > 0.0) {
                    endMeters = -sqrt(surfaceDiscriminant);
                }
                const float splitMeters = clamp(
                    observerProjectionMeters + cloudSample.meanHitDistanceMeters, startMeters, endMeters
                );
                float3 transmittanceBelow = float3(1.0, 1.0, 1.0);
                float3 transmittanceAbove = float3(1.0, 1.0, 1.0);
                float unusedVisibility = 0.0;
                float3 unusedSunlight = float3(0.0, 0.0, 0.0);
                const float3 inscatterBelow = evaluateAtmosphericShellSegment(
                    viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, closestPointMeters,
                    impactDistanceSquared, startMeters, splitMeters, planetRadiusMeters, densityScaleHeightMeters,
                    solarAngularRadiusRadians, uniforms.atmosphericOptics, 4, true, transmittanceBelow,
                    unusedVisibility, unusedSunlight, uniforms.layout.eclipseGeometry, enableLunarEclipse
                );
                const float3 inscatterAbove = evaluateAtmosphericShellSegment(
                    viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, closestPointMeters,
                    impactDistanceSquared, splitMeters, endMeters, planetRadiusMeters, densityScaleHeightMeters,
                    solarAngularRadiusRadians, uniforms.atmosphericOptics, 4, true, transmittanceAbove,
                    unusedVisibility, unusedSunlight, uniforms.layout.eclipseGeometry, enableLunarEclipse
                );
                totalTransmittance = transmittanceBelow * cloudSample.transmittance * transmittanceAbove;
                totalInscatter =
                    inscatterBelow + transmittanceBelow * (cloudSample.radiance + cloudSample.transmittance * inscatterAbove);
            } else {
                totalTransmittance = float3(cloudSample.transmittance, cloudSample.transmittance, cloudSample.transmittance);
                totalInscatter = cloudSample.radiance;
            }
        } else {
            totalInscatter = evaluateAtmosphericShellRadiance(
                viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
                densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians,
                uniforms.atmosphericOptics, totalTransmittance, -1.0, uniforms.layout.eclipseGeometry,
                enableLunarEclipse
            );
        }
    }

    // Evaluate space sky AFTER atmosphere & clouds: skip completely under opaque thick atmospheres / overcast, and
    // use Sun+Moon-only fast path in bright daytime when faint starlight is >500x below scattered sky luminance.
    const float maximumTransmittance = max(totalTransmittance.x, max(totalTransmittance.y, totalTransmittance.z));
    float3 spaceSkyRadiance = float3(0.0, 0.0, 0.0);
    if (maximumTransmittance >= 1.0e-7) {
        const float skyInscatterLuminance = dot(totalInscatter, float3(0.2126, 0.7152, 0.0722));
        if (atmospherePressureScale > 0.0 && skyInscatterLuminance > 0.15 &&
            maximumTransmittance * 0.05 < skyInscatterLuminance * 0.002) {
            spaceSkyRadiance = evaluateDaytimeSunAndMoonSky(
                input.worldRay, rightRayStep, downRayStep, uniforms.layout,
                sunHeightAboveHorizonRadians, observerUpDirection);
        } else {
            spaceSkyRadiance = evaluateSpaceSky(
                input.worldRay, rightRayStep, downRayStep, uniforms.layout,
                sunHeightAboveHorizonRadians, observerUpDirection);
        }
    }

    const float3 radiance = spaceSkyRadiance * totalTransmittance + totalInscatter;
    if (uniforms.atmosphericShellParameters.w > 0.5) {
        const float3 exposedRadiance =
            max(radiance * uniforms.worldLookAndExposure.w, float3(0.0, 0.0, 0.0));
        return float4(min(exposedRadiance, float3(65000.0, 65000.0, 65000.0)), 1.0);
    }
    return float4(encodeLinearToDitheredSrgb(
        applyAgxToneMapping(radiance, uniforms.worldLookAndExposure.w), input.clipPosition.xy), 1.0);
}
