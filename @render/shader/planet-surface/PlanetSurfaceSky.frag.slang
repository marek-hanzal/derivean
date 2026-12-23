#include "planet-surface/PlanetSurfaceSkyOutput.slang"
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
    const PlanetSurfaceSkyRayContext rayContext = buildPlanetSurfaceSkyRayContext(uniforms, input.worldRay);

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
            rayContext.viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
            uniforms.layout.moonDirectionAndAngularRadius.xyz, uniforms.worldRight.w,
            rayContext.observerPositionMeters, rayContext.planetRadiusMeters, densityScaleHeightMeters,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, input.clipPosition.xy,
            uniforms.layout.eclipseGeometry, enableLunarEclipse
        );
        const HighCirrusDualCrossingSample cirrusSample = evaluateHighCirrusCloudSheet(
            rayContext.viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, rayContext.observerPositionMeters,
            rayContext.planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
            uniforms.atmosphericOptics, uniforms.layout.eclipseGeometry, enableLunarEclipse
        );

        // Three-layer distance-ordered in-place compositing keeps atmospheric quadrature identical across clear-sky,
        // cumulus-edge, near-cirrus, and far-cirrus pixels with exact intervening air attenuation.
        totalInscatter = evaluateAtmosphericShellRadiance(
            rayContext.viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, rayContext.observerPositionMeters,
            rayContext.planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, totalTransmittance, -1.0,
            uniforms.layout.eclipseGeometry, enableLunarEclipse, true,
            cloudSample.hitCloudDeck ? cloudSample.radiance : float3(0.0, 0.0, 0.0),
            cloudSample.hitCloudDeck ? cloudSample.transmittance : 1.0,
            cloudSample.hitCloudDeck ? cloudSample.meanHitDistanceMeters : -1.0,
            cirrusSample.nearCrossing.hitCloudDeck ? cirrusSample.nearCrossing.radiance : float3(0.0, 0.0, 0.0),
            cirrusSample.nearCrossing.hitCloudDeck ? cirrusSample.nearCrossing.transmittance : 1.0,
            cirrusSample.nearCrossing.hitCloudDeck ? cirrusSample.nearCrossing.meanHitDistanceMeters : -1.0,
            cirrusSample.farCrossing.hitCloudDeck ? cirrusSample.farCrossing.radiance : float3(0.0, 0.0, 0.0),
            cirrusSample.farCrossing.hitCloudDeck ? cirrusSample.farCrossing.transmittance : 1.0,
            cirrusSample.farCrossing.hitCloudDeck ? cirrusSample.farCrossing.meanHitDistanceMeters : -1.0,
            rayContext.requestedOccluderRadiusMeters
        );
    }

    // Evaluate space sky AFTER atmosphere & clouds: rays occluded by the solid planet never leak background stars,
    // and the night-calibrated starfield and Milky Way smoothly wash out as sunlit atmospheric inscatter rises
    // through nautical/civil twilight [0.0015, 0.012].
    const float maximumTransmittance = max(totalTransmittance.x, max(totalTransmittance.y, totalTransmittance.z));
    float3 spaceSkyRadiance = float3(0.0, 0.0, 0.0);
    if (!rayContext.occludedBySolidPlanet && maximumTransmittance >= 1.0e-7) {
        const float skyInscatterLuminance = dot(totalInscatter, float3(0.2126, 0.7152, 0.0722));
        const float starVisibility = atmospherePressureScale > 0.0
            ? (1.0 - smoothstep(0.0015, 0.012, skyInscatterLuminance))
            : 1.0;
        if (starVisibility <= 0.0) {
            spaceSkyRadiance = evaluateDaytimeSunAndMoonSky(
                input.worldRay, rightRayStep, downRayStep, uniforms.layout,
                rayContext.sunHeightAboveHorizonRadians, rayContext.observerUpDirection);
        } else {
            spaceSkyRadiance = evaluateSpaceSky(
                input.worldRay, rightRayStep, downRayStep, uniforms.layout,
                rayContext.sunHeightAboveHorizonRadians, rayContext.observerUpDirection, starVisibility);
        }
    }

    const float3 radiance = spaceSkyRadiance * totalTransmittance + totalInscatter;
    return resolvePlanetSurfaceSkyDisplayOutput(radiance, uniforms, input.clipPosition.xy);
}
