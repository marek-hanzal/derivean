// Single-command indirect adaptive patch vertex shader for the 10x10 km folded-slab macro landscape.
// Uses exact FP32 bilinear macro elevation (bit-identical across all LOD levels, zero float16 stair-steps) plus
// continuous distance-filtered analytical strata/cleavage displacement with watertight downward perimeter skirts.

#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D macroElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D macroNormalOcclusionTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer leafPatchNodes : register(t2, space0);
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space1);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
Sampler2D macroElevationTexture;
Sampler2D macroNormalOcclusionTexture;
StructuredBuffer<CatalogMacroQuadtreeNode> leafPatchNodes;
#endif

struct CatalogMacroLandscapeVertexOutput {
    precise float4 clipPosition : SV_Position;
    float2 domainHorizontalMeters : TEXCOORD0;
    float3 worldPositionMeters : TEXCOORD1;
    float macroElevationMeters : TEXCOORD2;
};

CatalogMacroQuadtreeNode loadLeafPatchNode(uint instanceIdentifier) {
#ifdef DERIVEAN_DXIL
    return leafPatchNodes.Load<CatalogMacroQuadtreeNode>(instanceIdentifier * 16u);
#else
    return leafPatchNodes[instanceIdentifier];
#endif
}

[shader("vertex")]
CatalogMacroLandscapeVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                             uint instanceIdentifier : SV_InstanceID) {
    const CatalogMacroQuadtreeNode patchNode = loadLeafPatchNode(instanceIdentifier);
    const float2 patchOriginMeters = patchNode.originEdgeAndLevel.xy;
    const float patchEdgeMeters = patchNode.originEdgeAndLevel.z;
    const float vertexSpacingMeters = patchEdgeMeters * (1.0 / float(catalogMacroPatchQuadsPerSide));

    uint eastIndex = 0u;
    uint southIndex = 0u;
    bool isSkirt = false;
    decodeMacroPatchVertexIndices(vertexIdentifier, eastIndex, southIndex, isSkirt);

    const float2 domainHorizontalMeters =
        patchOriginMeters + float2(float(eastIndex), float(southIndex)) * vertexSpacingMeters;

    const float macroElevationMeters = sampleMacroElevationFp32Bilinear(macroElevationTexture, domainHorizontalMeters);
    const float rockExposure =
        macroNormalOcclusionTexture.SampleLevel(saturate(domainHorizontalToCacheNormalized(domainHorizontalMeters)), 0.0).z;

    // Use continuous eye-distance filter width so neighboring LOD patches agree exactly on shared border vertices!
    const float3 macroPositionMeters = float3(domainHorizontalMeters.x, macroElevationMeters, domainHorizontalMeters.y);
    const float eyeDistanceMeters = max(length(macroUniforms.cameraOriginAndVerticalHalfTangent.xyz - macroPositionMeters), 4.0);
    const float viewportHeightPixels = max(macroUniforms.cameraUpUnitAndViewportHeightPixels.w, 240.0);
    const float vertexFilterWidthMeters =
        clamp(eyeDistanceMeters * (2.0 * macroUniforms.cameraOriginAndVerticalHalfTangent.w) / viewportHeightPixels * 1.15,
              0.12, 16.0);

    float strataPhase = 0.0;
    const float fineDetailMeters = evaluateFineStructuralDetailMeters(
        domainHorizontalMeters, macroElevationMeters, rockExposure, 0.78, vertexFilterWidthMeters, strataPhase);
    float elevationMeters = max(macroElevationMeters + fineDetailMeters, 8.0);

    if (isSkirt) {
        const float skirtDropMeters = clamp(patchEdgeMeters * 0.095, 0.45, 140.0);
        elevationMeters -= skirtDropMeters;
    }

    const float3 worldPositionMeters = float3(domainHorizontalMeters.x, elevationMeters, domainHorizontalMeters.y);
    CatalogMacroLandscapeVertexOutput output;
    output.clipPosition = projectWorldPointReverseZ(macroUniforms, worldPositionMeters);
    output.domainHorizontalMeters = domainHorizontalMeters;
    output.worldPositionMeters = worldPositionMeters;
    output.macroElevationMeters = macroElevationMeters;
    return output;
}
