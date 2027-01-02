#include "planet-surface/PlanetSurfaceSkyOutput.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[[vk::binding(2, 2)]] Sampler2D<half4> halfResolutionSkyInscatterTexture : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D<half4> halfResolutionSkyOpticalDepthTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D<half4> halfResolutionAuroraAirglowTexture : register(t4, space2) : register(s4, space2);

// Full-resolution planet-surface sky composite: bilinearly upsamples the offscreen half-resolution atmospheric
// shell + volumetric cloud layer (interpolating Beer-Lambert optical depth so transmittance upsamples geometrically)
// and composites crisp full-resolution analytical Sun/Moon/planets/stars/Milky Way against the hardware depth buffer.
[shader("fragment")]
half4 fragmentMain(PlanetSurfaceSkyVertexOutput input) : SV_Target {
    const float3 rightRayStep = ddx(input.worldRay);
    const float3 downRayStep = ddy(input.worldRay);
    const PlanetSurfaceSkyRayContext rayContext = buildPlanetSurfaceSkyRayContext(uniforms, input.worldRay);

    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    float3 totalInscatter = float3(0.0, 0.0, 0.0);
    float3 auroraAirglowRadiance = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale > 0.0) {
        const float3 rayOffsetFromLook = input.worldRay - uniforms.worldLookAndExposure.xyz;
        const float normalizedDeviceX =
            dot(rayOffsetFromLook, uniforms.worldRight.xyz) /
            max(dot(uniforms.worldRight.xyz, uniforms.worldRight.xyz), 1.0e-8);
        const float normalizedDeviceY =
            dot(rayOffsetFromLook, uniforms.worldUp.xyz) /
            max(dot(uniforms.worldUp.xyz, uniforms.worldUp.xyz), 1.0e-8);
        const float2 skyTextureCoordinate =
            saturate(float2(0.5 * normalizedDeviceX + 0.5, 0.5 - 0.5 * normalizedDeviceY));
        totalInscatter = float3(halfResolutionSkyInscatterTexture.SampleLevel(skyTextureCoordinate, 0.0).rgb);
        if (!rayContext.occludedBySolidPlanet) {
            const float3 interpolatedOpticalDepth = float3(
                max(halfResolutionSkyOpticalDepthTexture.SampleLevel(skyTextureCoordinate, 0.0).rgb,
                    half3(0.0h, 0.0h, 0.0h)));
            totalTransmittance = exp(-interpolatedOpticalDepth);
            if (uniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.w > 1.0e-4) {
                auroraAirglowRadiance = float3(
                    sanitizeHalfRadiance3(halfResolutionAuroraAirglowTexture.SampleLevel(skyTextureCoordinate, 0.0).rgb));
            }
        } else {
            totalTransmittance = float3(0.0, 0.0, 0.0);
        }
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

    // Stars shine cleanly through transparent upper-atmosphere aurora curtains and airglow, while volumetric clouds,
    // cirrus sheets, and horizon air mass inside totalTransmittance naturally occlude curtains from below.
    const float3 radiance = (spaceSkyRadiance + auroraAirglowRadiance) * totalTransmittance + totalInscatter;
    return resolvePlanetSurfaceSkyDisplayOutput(radiance, uniforms, input.clipPosition.xy);
}
