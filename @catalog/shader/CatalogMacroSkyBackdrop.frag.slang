// Sky & horizon studio backdrop fragment pass rendered behind the 10x10 km macro landscape.

#include "world/CameraDisplayTransform.slang"
#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space3);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
#endif

struct CatalogMacroSkyFragmentInput {
    float4 clipPosition : SV_Position;
    float2 viewportNormalizedPosition : TEXCOORD0;
};

[shader("fragment")]
float4 fragmentMain(CatalogMacroSkyFragmentInput input) : SV_Target {
    const float verticalHalfTangent = macroUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float aspectRatio = macroUniforms.cameraRightUnitAndAspectRatio.w;
    const float3 rayDirectionUnit = normalize(
        macroUniforms.cameraForwardAndExposureScale.xyz +
        macroUniforms.cameraRightUnitAndAspectRatio.xyz * (input.viewportNormalizedPosition.x * verticalHalfTangent * aspectRatio) +
        macroUniforms.cameraUpUnitAndViewportHeightPixels.xyz * (input.viewportNormalizedPosition.y * verticalHalfTangent));
    const float3 linearSkyRadiance = evaluateMacroSkyBackdropRadiance(macroUniforms, rayDirectionUnit);
    const float3 toneMappedLinear = applyAgxToneMapping(linearSkyRadiance, macroUniforms.cameraForwardAndExposureScale.w);
    const float3 displayColor = encodeLinearToDitheredSrgb(toneMappedLinear, input.clipPosition.xy);
    return float4(displayColor, 1.0);
}
