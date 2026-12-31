// Single-command indirect adaptive patch vertex shader for the 10x10 km folded-slab macro landscape.
// Uses exact FP32 bilinear macro elevation (bit-identical across all LOD levels, zero float16 stair-steps) with
// smooth close-range C2 Cubic B-Spline height reconstruction and watertight downward perimeter skirts.

#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D macroElevationTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer leafPatchNodes : register(t1, space0);
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space1);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
Sampler2D macroElevationTexture;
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

    const float bilinearElevationMeters =
        sampleMacroElevationFp32Bilinear(macroElevationTexture, domainHorizontalMeters);

    // Use continuous eye-distance weight so neighboring LOD patches agree identically on shared border vertices.
    const float3 referencePositionMeters =
        float3(domainHorizontalMeters.x, bilinearElevationMeters, domainHorizontalMeters.y);
    const float eyeDistanceMeters =
        max(length(macroUniforms.cameraOriginAndVerticalHalfTangent.xyz - referencePositionMeters), 4.0);
    const float cubicElevationWeight = 1.0 - smoothstep(1800.0, 2400.0, eyeDistanceMeters);
    const float macroElevationMeters =
        cubicElevationWeight > 0.001
            ? lerp(bilinearElevationMeters,
                   sampleMacroElevationFp32Cubic(macroElevationTexture, domainHorizontalMeters), cubicElevationWeight)
            : bilinearElevationMeters;

    float elevationMeters = max(macroElevationMeters, 8.0);
    if (isSkirt) {
        const float spacingSingleMeters = vertexSpacingMeters;
        const float spacingDoubleMeters = vertexSpacingMeters * 2.0;
        const float neighborEastSingle = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters + float2(spacingSingleMeters, 0.0));
        const float neighborWestSingle = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters - float2(spacingSingleMeters, 0.0));
        const float neighborSouthSingle = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters + float2(0.0, spacingSingleMeters));
        const float neighborNorthSingle = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters - float2(0.0, spacingSingleMeters));
        const float neighborEastDouble = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters + float2(spacingDoubleMeters, 0.0));
        const float neighborWestDouble = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters - float2(spacingDoubleMeters, 0.0));
        const float neighborSouthDouble = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters + float2(0.0, spacingDoubleMeters));
        const float neighborNorthDouble = sampleMacroElevationFp32Nearest(
            macroElevationTexture, domainHorizontalMeters - float2(0.0, spacingDoubleMeters));
        const float minimumNeighborMeters = min(
            min(min(neighborEastSingle, neighborWestSingle), min(neighborSouthSingle, neighborNorthSingle)),
            min(min(neighborEastDouble, neighborWestDouble), min(neighborSouthDouble, neighborNorthDouble)));
        const float maximumNeighborMeters = max(
            max(max(neighborEastSingle, neighborWestSingle), max(neighborSouthSingle, neighborNorthSingle)),
            max(max(neighborEastDouble, neighborWestDouble), max(neighborSouthDouble, neighborNorthDouble)));
        const float localReliefDropMeters =
            max(elevationMeters - minimumNeighborMeters, maximumNeighborMeters - elevationMeters);
        const float skirtDropMeters =
            clamp(max(patchEdgeMeters * 0.24, localReliefDropMeters * 2.2 + 12.0), 1.5, 480.0);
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
