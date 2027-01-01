// Dedicated smooth continuous water-surface vertex shader reusing the adaptive quadtree leafPatchNodes buffer.
// Renders the un-kinked smooth water plane/grade sheet against hardware Reverse-Z D32_FLOAT terrain depth so every
// shoreline, cliff foot, cut-bank, sea stack, and sand spit intersects with sub-pixel exact precision (ZERO sawtooth
// water teeth!). Skirt vertices stay flush with the water plane so perimeter skirts degenerate cleanly.

#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D macroWaterSurfaceTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer leafPatchNodes : register(t1, space0);
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space1);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
Sampler2D macroWaterSurfaceTexture;
StructuredBuffer<CatalogMacroQuadtreeNode> leafPatchNodes;
#endif

struct CatalogMacroWaterSurfaceVertexOutput {
    precise float4 clipPosition : SV_Position;
    float2 domainHorizontalMeters : TEXCOORD0;
    float3 worldPositionMeters : TEXCOORD1;
    float waterSurfaceElevationMeters : TEXCOORD2;
};

CatalogMacroQuadtreeNode loadWaterLeafPatchNode(uint instanceIdentifier) {
#ifdef DERIVEAN_DXIL
    return leafPatchNodes.Load<CatalogMacroQuadtreeNode>(instanceIdentifier * 16u);
#else
    return leafPatchNodes[instanceIdentifier];
#endif
}

[shader("vertex")]
CatalogMacroWaterSurfaceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                uint instanceIdentifier : SV_InstanceID) {
    const CatalogMacroQuadtreeNode patchNode = loadWaterLeafPatchNode(instanceIdentifier);
    const float2 patchOriginMeters = patchNode.originEdgeAndLevel.xy;
    const float patchEdgeMeters = patchNode.originEdgeAndLevel.z;
    const float vertexSpacingMeters = patchEdgeMeters * (1.0 / float(catalogMacroPatchQuadsPerSide));

    uint eastIndex = 0u;
    uint southIndex = 0u;
    bool isSkirt = false;
    decodeMacroPatchVertexIndices(vertexIdentifier, eastIndex, southIndex, isSkirt);

    const float2 domainHorizontalMeters =
        patchOriginMeters + float2(float(eastIndex), float(southIndex)) * vertexSpacingMeters;
    const float waterElevationMeters =
        max(sampleMacroElevationFp32Bilinear(macroWaterSurfaceTexture, domainHorizontalMeters), 8.0);
    const float3 worldPositionMeters = float3(domainHorizontalMeters.x, waterElevationMeters, domainHorizontalMeters.y);

    CatalogMacroWaterSurfaceVertexOutput output;
    output.clipPosition = projectWorldPointReverseZ(macroUniforms, worldPositionMeters);
    output.domainHorizontalMeters = domainHorizontalMeters;
    output.worldPositionMeters = worldPositionMeters;
    output.waterSurfaceElevationMeters = waterElevationMeters;
    return output;
}
