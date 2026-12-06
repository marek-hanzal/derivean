struct SurfaceVertexUniforms {
    float4x4 viewProjectionMatrix;
    uint maximumQuadCapacity;
    uint reservedPadding0;
    uint reservedPadding1;
    uint reservedPadding2;
};

struct SurfaceRenderQuad {
    float4 boundsAndFaceSlot;       // x = minEast, y = minWorldSouth, z = cellSpacingMeters, w = faceSlotFloat
    float4 heightsThermalOcclusion; // x = bottomHeight, y = topHeight, z = temperatureKelvin, w = ambientOcclusionFactor
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceVertexUniforms> uniforms : register(b0, space1);
StructuredBuffer<SurfaceRenderQuad> visibleQuads : register(t0, space0);
#else
ConstantBuffer<SurfaceVertexUniforms> uniforms;
StructuredBuffer<SurfaceRenderQuad> visibleQuads;
#endif

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    float elevationOffsetMeters : TEXCOORD2;
    float flowSpeedMetersPerSecond : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
};

// Ultra-thin indirect vertex puller reading 1 compact 32-byte frustum-culled quad from GPU compute output.
[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const uint quadIndex = vertexIdentifier / 6u;
    const uint cornerVertexInQuad = vertexIdentifier % 6u;

    if (quadIndex >= uniforms.maximumQuadCapacity) {
        VertexOutput degenerateOutput;
        degenerateOutput.clipPosition = float4(0.0, 0.0, 0.0, 0.0);
        degenerateOutput.normalDirection = float3(0.0, 1.0, 0.0);
        degenerateOutput.temperatureKelvin = 2250.0;
        degenerateOutput.elevationOffsetMeters = 0.0;
        degenerateOutput.flowSpeedMetersPerSecond = 0.0;
        degenerateOutput.ambientOcclusionFactor = 1.0;
        degenerateOutput.cellCoordinate = float2(0.5, 0.5);
        return degenerateOutput;
    }

    const SurfaceRenderQuad quad = visibleQuads[quadIndex];
    const float minimumEastMeters = quad.boundsAndFaceSlot.x;
    const float minimumWorldSouthMeters = quad.boundsAndFaceSlot.y;
    const float cellSpacingMeters = quad.boundsAndFaceSlot.z;
    const uint faceSlot = uint(quad.boundsAndFaceSlot.w + 0.5);
    const float maximumEastMeters = minimumEastMeters + cellSpacingMeters;
    const float maximumWorldSouthMeters = minimumWorldSouthMeters + cellSpacingMeters;

    const float bottomHeightMeters = quad.heightsThermalOcclusion.x;
    const float topHeightMeters = quad.heightsThermalOcclusion.y;
    const float temperatureKelvin = quad.heightsThermalOcclusion.z;
    const float topAmbientOcclusion = quad.heightsThermalOcclusion.w;

    static const uint kQuadCornerLookup[6] = {0u, 1u, 2u, 0u, 2u, 3u};
    const uint cornerIndex = kQuadCornerLookup[cornerVertexInQuad];
    static const float2 kQuadTextureCoordinates[4] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    float3 vertexPosition = float3(0.0, 0.0, 0.0);
    float3 vertexNormal = float3(0.0, 1.0, 0.0);
    float ambientOcclusionFactor = topAmbientOcclusion;

    if (faceSlot == 0u) {
        vertexNormal = float3(0.0, 1.0, 0.0);
        if (cornerIndex == 0u) vertexPosition = float3(minimumEastMeters, topHeightMeters, maximumWorldSouthMeters);
        else if (cornerIndex == 1u) vertexPosition = float3(maximumEastMeters, topHeightMeters, maximumWorldSouthMeters);
        else if (cornerIndex == 2u) vertexPosition = float3(maximumEastMeters, topHeightMeters, minimumWorldSouthMeters);
        else vertexPosition = float3(minimumEastMeters, topHeightMeters, minimumWorldSouthMeters);
    } else if (faceSlot == 1u) {
        vertexNormal = float3(1.0, 0.0, 0.0);
        ambientOcclusionFactor = (cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.16);
        if (cornerIndex == 0u) vertexPosition = float3(maximumEastMeters, bottomHeightMeters, maximumWorldSouthMeters);
        else if (cornerIndex == 1u) vertexPosition = float3(maximumEastMeters, bottomHeightMeters, minimumWorldSouthMeters);
        else if (cornerIndex == 2u) vertexPosition = float3(maximumEastMeters, topHeightMeters, minimumWorldSouthMeters);
        else vertexPosition = float3(maximumEastMeters, topHeightMeters, maximumWorldSouthMeters);
    } else if (faceSlot == 2u) {
        vertexNormal = float3(-1.0, 0.0, 0.0);
        ambientOcclusionFactor = (cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.16);
        if (cornerIndex == 0u) vertexPosition = float3(minimumEastMeters, bottomHeightMeters, minimumWorldSouthMeters);
        else if (cornerIndex == 1u) vertexPosition = float3(minimumEastMeters, bottomHeightMeters, maximumWorldSouthMeters);
        else if (cornerIndex == 2u) vertexPosition = float3(minimumEastMeters, topHeightMeters, maximumWorldSouthMeters);
        else vertexPosition = float3(minimumEastMeters, topHeightMeters, minimumWorldSouthMeters);
    } else if (faceSlot == 3u) {
        vertexNormal = float3(0.0, 0.0, -1.0);
        ambientOcclusionFactor = (cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.16);
        if (cornerIndex == 0u) vertexPosition = float3(maximumEastMeters, bottomHeightMeters, minimumWorldSouthMeters);
        else if (cornerIndex == 1u) vertexPosition = float3(minimumEastMeters, bottomHeightMeters, minimumWorldSouthMeters);
        else if (cornerIndex == 2u) vertexPosition = float3(minimumEastMeters, topHeightMeters, minimumWorldSouthMeters);
        else vertexPosition = float3(maximumEastMeters, topHeightMeters, minimumWorldSouthMeters);
    } else {
        vertexNormal = float3(0.0, 0.0, 1.0);
        ambientOcclusionFactor = (cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.16);
        if (cornerIndex == 0u) vertexPosition = float3(minimumEastMeters, bottomHeightMeters, maximumWorldSouthMeters);
        else if (cornerIndex == 1u) vertexPosition = float3(maximumEastMeters, bottomHeightMeters, maximumWorldSouthMeters);
        else if (cornerIndex == 2u) vertexPosition = float3(maximumEastMeters, topHeightMeters, maximumWorldSouthMeters);
        else vertexPosition = float3(minimumEastMeters, topHeightMeters, maximumWorldSouthMeters);
    }

    VertexOutput output;
    output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(vertexPosition, 1.0));
    output.normalDirection = vertexNormal;
    output.temperatureKelvin = temperatureKelvin;
    output.elevationOffsetMeters = topHeightMeters;
    output.flowSpeedMetersPerSecond = 0.0;
    output.ambientOcclusionFactor = ambientOcclusionFactor;
    output.cellCoordinate = kQuadTextureCoordinates[cornerIndex];
    return output;
}
