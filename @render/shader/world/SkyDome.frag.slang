#include "world/CameraDisplayTransform.slang"
#include "SiderealStarfield.slang"
#include "SkyRadiance.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<SkyDomeUniforms> skyDomeUniforms : register(b0, space3);
#else
ConstantBuffer<SkyDomeUniforms> skyDomeUniforms;
#endif

struct SkyDomeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 unnormalizedViewRay : TEXCOORD0;
};

[shader("fragment")]
float4 fsMain(SkyDomeVertexOutput input) : SV_Target {
    const float3 viewDirectionUnit = normalize(input.unnormalizedViewRay);
    const float toneMapExposure = max(skyDomeUniforms.atmosphereAndExposure.y, 0.01);
    const float3 viewRayRightPerPixel = ddx(input.unnormalizedViewRay);
    const float3 viewRayDownPerPixel = ddy(input.unnormalizedViewRay);
    float solarDiscCoverage;
    float3 skyDomeRadiance;
    float3 starlightTransmittance;
    float3 photosphereRadiance;
    const float3 skyAndCoronaRadiance = evaluateDirectionalSkyRadiance(
        viewDirectionUnit, skyDomeUniforms, solarDiscCoverage, skyDomeRadiance, starlightTransmittance, photosphereRadiance
    );

    // Physical daytime sky luminance suppresses starfield contrast naturally (zero stars in bright 1-bar daylight,
    // full crisp stars in vacuum space and twilight/night) while skipping starfield ALU when fully occluded.
    const float skyBackgroundLuminance = dot(skyDomeRadiance, float3(0.2126, 0.7152, 0.0722));
    const float starContrastVisibility = 1.0 / (1.0 + skyBackgroundLuminance * 280.0);
    float3 starfieldRadiance = float3(0.0, 0.0, 0.0);
    if (starContrastVisibility > 0.03 && solarDiscCoverage < 0.999) {
        const float3x3 celestialAxes = float3x3(
            skyDomeUniforms.celestialBasisEastOrAxisX.xyz,
            skyDomeUniforms.celestialBasisUpOrAxisY.xyz,
            skyDomeUniforms.celestialBasisSouthOrAxisZ.xyz
        );
        starfieldRadiance = evaluateSiderealStarfield(
            mul(input.unnormalizedViewRay, celestialAxes),
            mul(viewRayRightPerPixel, celestialAxes),
            mul(viewRayDownPerPixel, celestialAxes)
        ) * (starContrastVisibility * (1.0 - solarDiscCoverage)) *
            starlightTransmittance;
    }

    const float3 toneMappedLinear = applyAgxToneMapping(skyAndCoronaRadiance + photosphereRadiance + starfieldRadiance, toneMapExposure);
    return float4(encodeLinearToSrgb(toneMappedLinear), 1.0);
}
