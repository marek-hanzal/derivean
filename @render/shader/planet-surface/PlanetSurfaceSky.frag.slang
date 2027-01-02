#include "planet-surface/PlanetSurfaceSkyOutput.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[[vk::binding(2, 2)]] Sampler2D<half4> halfResolutionSkyInscatterTexture : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D<half4> halfResolutionSkyOpticalDepthTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D<half4> halfResolutionAuroraAirglowTexture : register(t4, space2) : register(s4, space2);

// Full-resolution planet-surface sky composite: performs a 4-tap validity-weighted bilateral upsample of the
// offscreen atmospheric shell + volumetric cloud layer (rejecting solid-planet-occluded texels along mountain and
// horizon silhouettes so zero dark dotted stairsteps bleed across ridges, while interpolating Beer-Lambert optical
// depth geometrically) and composites crisp full-resolution analytical Sun/Moon/planets/stars/Milky Way.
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

        uint skyLayerWidth = 1u;
        uint skyLayerHeight = 1u;
        halfResolutionSkyInscatterTexture.GetDimensions(skyLayerWidth, skyLayerHeight);
        const float2 skyDimensions = float2(float(max(skyLayerWidth, 1u)), float(max(skyLayerHeight, 1u)));
        const float2 inverseSkyDimensions = float2(1.0, 1.0) / skyDimensions;
        const float2 texelSpace = skyTextureCoordinate * skyDimensions - float2(0.5, 0.5);
        const int2 baseTexel = int2(floor(texelSpace));
        const float2 bilinearFraction = saturate(texelSpace - float2(baseTexel));
        const float bilinearWeights[4] = {
            (1.0 - bilinearFraction.x) * (1.0 - bilinearFraction.y),
            bilinearFraction.x * (1.0 - bilinearFraction.y),
            (1.0 - bilinearFraction.x) * bilinearFraction.y,
            bilinearFraction.x * bilinearFraction.y,
        };
        const int2 tapOffsets[4] = {int2(0, 0), int2(1, 0), int2(0, 1), int2(1, 1)};

        float3 weightedInscatter = float3(0.0, 0.0, 0.0);
        float3 weightedOpticalDepth = float3(0.0, 0.0, 0.0);
        float validWeightSum = 0.0;
        bool allTapsValid = true;

        [unroll]
        for (int tapIndex = 0; tapIndex < 4; ++tapIndex) {
            const int tapX = clamp(baseTexel.x + tapOffsets[tapIndex].x, 0, int(max(skyLayerWidth, 1u)) - 1);
            const int tapY = clamp(baseTexel.y + tapOffsets[tapIndex].y, 0, int(max(skyLayerHeight, 1u)) - 1);
            const float2 tapCoordinate = (float2(float(tapX), float(tapY)) + float2(0.5, 0.5)) * inverseSkyDimensions;
            const float4 tapInscatter = float4(halfResolutionSkyInscatterTexture.SampleLevel(tapCoordinate, 0.0));
            const float4 tapOpticalDepth = float4(halfResolutionSkyOpticalDepthTexture.SampleLevel(tapCoordinate, 0.0));
            const float3 safeOpticalDepth = max(tapOpticalDepth.rgb, float3(0.0, 0.0, 0.0));
            const float tapWeight = bilinearWeights[tapIndex];
            // Reject strictly unshaded/scissored black texels (inscatter.a < -0.25) so zero dark stairsteps bleed
            // upward across mountain or horizon silhouettes while preserving exact bilinear filtering everywhere else.
            if (tapInscatter.a >= -0.25) {
                weightedInscatter += tapInscatter.rgb * tapWeight;
                weightedOpticalDepth += safeOpticalDepth * tapWeight;
                validWeightSum += tapWeight;
            } else {
                allTapsValid = false;
            }
        }

        const bool useHardwareBilinear = allTapsValid || validWeightSum <= 1.0e-4;
        totalInscatter = useHardwareBilinear
            ? float3(halfResolutionSkyInscatterTexture.SampleLevel(skyTextureCoordinate, 0.0).rgb)
            : (weightedInscatter / validWeightSum);
        if (!rayContext.occludedBySolidPlanet) {
            const float3 interpolatedOpticalDepth = useHardwareBilinear
                ? max(float3(halfResolutionSkyOpticalDepthTexture.SampleLevel(skyTextureCoordinate, 0.0).rgb),
                      float3(0.0, 0.0, 0.0))
                : (weightedOpticalDepth / validWeightSum);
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
