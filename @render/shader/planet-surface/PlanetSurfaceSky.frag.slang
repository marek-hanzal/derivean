#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "space-sky/EvaluateSpaceSky.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/HighCirrusCloudSheet.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);

[shader("fragment")]
float4 fragmentMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const float3 observerPositionMeters = uniforms.observerPositionMeters.xyz;
    const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
    const float observerRadiusMeters = length(observerPositionMeters);
    const float3 observerUpDirection = observerRadiusMeters > 0.0 ?
        (observerPositionMeters / observerRadiusMeters) : float3(0.0);
    const float3 viewDirectionUnit = normalize(input.worldRay);
    const float requestedOccluderRadiusMeters =
        uniforms.observerPositionMeters.w > 0.0 ? uniforms.observerPositionMeters.w : planetRadiusMeters;
    const float effectiveOccluderRadiusMeters =
        min(requestedOccluderRadiusMeters, max(observerRadiusMeters - 10000.0, 1.0));
    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const bool occludedBySolidPlanet = (observerProjectionMeters < 0.0) &&
        (dot(closestPointMeters, closestPointMeters) < effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters);
    const float sunHeightAboveHorizonRadians = evaluateSunHeightAbovePlanetLimbRadians(
        observerPositionMeters,
        planetRadiusMeters,
        uniforms.layout.sunDirectionAndIrradianceScale.xyz);

    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    float3 totalInscatter = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale > 0.0) {
        const float3 sunDirectionUnit = uniforms.layout.sunDirectionAndIrradianceScale.xyz;
        const float solarLuminosityScale = uniforms.layout.sunDirectionAndIrradianceScale.w;
        const float densityScaleHeightMeters = uniforms.atmosphericShellParameters.y;
        const float solarAngularRadiusRadians = asin(clamp(uniforms.layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
        const bool enableLunarEclipse = uniforms.layout.solarDiscAndEclipseModes.w > 0.5;

        const VolumetricCloudSample cloudSample = evaluateVolumetricCloudDeck3D(
            volumetricCloudShapeTexture, volumetricCloudDetailTexture,
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
            uniforms.layout.moonDirectionAndAngularRadius.xyz, uniforms.worldRight.w,
            observerPositionMeters, planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
            uniforms.atmosphericOptics, input.clipPosition.xy, uniforms.layout.eclipseGeometry, enableLunarEclipse
        );
        const HighCirrusDualCrossingSample cirrusSample = evaluateHighCirrusCloudSheet(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
            densityScaleHeightMeters, solarAngularRadiusRadians, uniforms.atmosphericOptics,
            uniforms.layout.eclipseGeometry, enableLunarEclipse
        );

        // Three-layer distance-ordered in-place compositing keeps atmospheric quadrature identical across clear-sky,
        // cumulus-edge, near-cirrus, and far-cirrus pixels with exact intervening air attenuation.
        totalInscatter = evaluateAtmosphericShellRadiance(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
            densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians, uniforms.atmosphericOptics,
            totalTransmittance, -1.0, uniforms.layout.eclipseGeometry, enableLunarEclipse, true,
            cloudSample.hitCloudDeck ? cloudSample.radiance : float3(0.0, 0.0, 0.0),
            cloudSample.hitCloudDeck ? cloudSample.transmittance : 1.0,
            cloudSample.hitCloudDeck ? cloudSample.meanHitDistanceMeters : -1.0,
            cirrusSample.nearCrossing.hitCloudDeck ? cirrusSample.nearCrossing.radiance : float3(0.0, 0.0, 0.0),
            cirrusSample.nearCrossing.hitCloudDeck ? cirrusSample.nearCrossing.transmittance : 1.0,
            cirrusSample.nearCrossing.hitCloudDeck ? cirrusSample.nearCrossing.meanHitDistanceMeters : -1.0,
            cirrusSample.farCrossing.hitCloudDeck ? cirrusSample.farCrossing.radiance : float3(0.0, 0.0, 0.0),
            cirrusSample.farCrossing.hitCloudDeck ? cirrusSample.farCrossing.transmittance : 1.0,
            cirrusSample.farCrossing.hitCloudDeck ? cirrusSample.farCrossing.meanHitDistanceMeters : -1.0,
            requestedOccluderRadiusMeters
        );
    }

    // Evaluate space sky AFTER atmosphere & clouds: rays occluded by the solid planet never leak background stars,
    // and the night-calibrated starfield and Milky Way smoothly wash out as sunlit atmospheric inscatter rises
    // through nautical/civil twilight [0.0015, 0.012].
    const float maximumTransmittance = max(totalTransmittance.x, max(totalTransmittance.y, totalTransmittance.z));
    float3 spaceSkyRadiance = float3(0.0, 0.0, 0.0);
    if (!occludedBySolidPlanet && maximumTransmittance >= 1.0e-7) {
        const float skyInscatterLuminance = dot(totalInscatter, float3(0.2126, 0.7152, 0.0722));
        const float starVisibility = atmospherePressureScale > 0.0
            ? (1.0 - smoothstep(0.0015, 0.012, skyInscatterLuminance))
            : 1.0;
        if (starVisibility <= 0.0) {
            spaceSkyRadiance = evaluateDaytimeSunAndMoonSky(
                input.worldRay, rightRayStep, downRayStep, uniforms.layout,
                sunHeightAboveHorizonRadians, observerUpDirection);
        } else {
            spaceSkyRadiance = evaluateSpaceSky(
                input.worldRay, rightRayStep, downRayStep, uniforms.layout,
                sunHeightAboveHorizonRadians, observerUpDirection, starVisibility);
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
