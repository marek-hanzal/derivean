struct SurfaceVertexUniforms {
    float4x4 viewProjectionMatrix;
    uint maximumQuadCapacity;
    uint reservedPadding0;
    uint reservedPadding1;
    uint reservedPadding2;
};

struct SurfaceRenderQuad {
    float4 boundsAndExtents;
    float4 cornerHeights;
    float4 cornerTemperatures;
    uint4 normalsAndMeta; // x = pack2(nSW, nSE), y = pack2(nNE, nNW), z = asuint(smoothSurfaceFactor), w = packedMeta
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
    float materialTableIndex : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
    float smoothSurfaceFactor : TEXCOORD6;
    float3 surfaceLocalPosition : TEXCOORD7;
    float4 vertexMaterialColorAndEmissivity : TEXCOORD8;
};

float3 unpackNormalXZ16(uint packed16) {
    const float nx = (float(packed16 & 255u) / 255.0) * 2.0 - 1.0;
    const float nz = (float((packed16 >> 8u) & 255u) / 255.0) * 2.0 - 1.0;
    const float ny = sqrt(max(1.0 - nx * nx - nz * nz, 1.0e-4));
    return normalize(float3(nx, ny, nz));
}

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
        degenerateOutput.materialTableIndex = 83.0;
        degenerateOutput.ambientOcclusionFactor = 1.0;
        degenerateOutput.cellCoordinate = float2(0.5, 0.5);
        degenerateOutput.smoothSurfaceFactor = 1.0;
        degenerateOutput.surfaceLocalPosition = float3(0.0, 0.0, 0.0);
        degenerateOutput.vertexMaterialColorAndEmissivity = float4(0.0, 0.0, 0.0, 0.0);
        return degenerateOutput;
    }

    const SurfaceRenderQuad quad = visibleQuads[quadIndex];
    const float minimumEastMeters = quad.boundsAndExtents.x;
    const float minimumWorldSouthMeters = quad.boundsAndExtents.y;
    const float maximumEastMeters = quad.boundsAndExtents.z;
    const float maximumWorldSouthMeters = quad.boundsAndExtents.w;

    const float smoothSurfaceFactor = asfloat(quad.normalsAndMeta.z);
    const uint packedMeta = quad.normalsAndMeta.w;
    const float topAmbientOcclusion = float(packedMeta & 255u) / 255.0;
    const uint faceSlot = (packedMeta >> 8u) & 7u;
    const float materialTableIndex = float(packedMeta >> 11u);

    static const uint kQuadCornerLookup[6] = {0u, 1u, 2u, 0u, 2u, 3u};
    const uint cornerIndex = kQuadCornerLookup[cornerVertexInQuad];
    static const float2 kQuadTextureCoordinates[4] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    float3 vertexPosition = float3(0.0, 0.0, 0.0);
    float3 vertexNormal = float3(0.0, 1.0, 0.0);
    float vertexTemperature = quad.cornerTemperatures.x;
    float vertexHeight = quad.cornerHeights.x;
    float ambientOcclusionFactor = topAmbientOcclusion;

    if (faceSlot == 0u || faceSlot == 5u) {
        // Top voxel face (faceSlot 0) or Distant Horizons continuous smooth terrain quad (faceSlot 5):
        // corners 0=SW(minE,maxS), 1=SE(maxE,maxS), 2=NE(maxE,minS), 3=NW(minE,minS) carry exact shared
        // heights, temperatures, and Phong-interpolated slope normals (#108).
        // Branchless corner selection keeps clipPosition bit-invariant across shared edges under Metal fast-math.
        const float cornerX[4] = {minimumEastMeters, maximumEastMeters, maximumEastMeters, minimumEastMeters};
        const float cornerZ[4] = {maximumWorldSouthMeters, maximumWorldSouthMeters, minimumWorldSouthMeters, minimumWorldSouthMeters};
        const float cornerH[4] = {quad.cornerHeights.x, quad.cornerHeights.y, quad.cornerHeights.z, quad.cornerHeights.w};
        const float cornerT[4] = {quad.cornerTemperatures.x, quad.cornerTemperatures.y, quad.cornerTemperatures.z, quad.cornerTemperatures.w};
        const uint cornerPackedN[4] = {
            quad.normalsAndMeta.x & 0xFFFFu,
            quad.normalsAndMeta.x >> 16u,
            quad.normalsAndMeta.y & 0xFFFFu,
            quad.normalsAndMeta.y >> 16u,
        };
        vertexHeight = cornerH[cornerIndex];
        vertexTemperature = cornerT[cornerIndex];
        vertexNormal = unpackNormalXZ16(cornerPackedN[cornerIndex]);
        vertexPosition = float3(cornerX[cornerIndex], vertexHeight, cornerZ[cornerIndex]);
    } else if (faceSlot == 1u) {
        // East wall (+X at maximumEastMeters): 0=bottomSouth, 1=bottomNorth, 2=topNorth, 3=topSouth
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(0.85, 0.52, 0.0));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
        if (cornerIndex == 0u) { vertexHeight = quad.cornerHeights.x; vertexPosition = float3(maximumEastMeters, vertexHeight, maximumWorldSouthMeters); }
        else if (cornerIndex == 1u) { vertexHeight = quad.cornerHeights.y; vertexPosition = float3(maximumEastMeters, vertexHeight, minimumWorldSouthMeters); }
        else if (cornerIndex == 2u) { vertexHeight = quad.cornerHeights.z; vertexPosition = float3(maximumEastMeters, vertexHeight, minimumWorldSouthMeters); }
        else { vertexHeight = quad.cornerHeights.w; vertexPosition = float3(maximumEastMeters, vertexHeight, maximumWorldSouthMeters); }
    } else if (faceSlot == 2u) {
        // West wall (-X at minimumEastMeters): 0=bottomNorth, 1=bottomSouth, 2=topSouth, 3=topNorth
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(-0.85, 0.52, 0.0));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
        if (cornerIndex == 0u) { vertexHeight = quad.cornerHeights.x; vertexPosition = float3(minimumEastMeters, vertexHeight, minimumWorldSouthMeters); }
        else if (cornerIndex == 1u) { vertexHeight = quad.cornerHeights.y; vertexPosition = float3(minimumEastMeters, vertexHeight, maximumWorldSouthMeters); }
        else if (cornerIndex == 2u) { vertexHeight = quad.cornerHeights.z; vertexPosition = float3(minimumEastMeters, vertexHeight, maximumWorldSouthMeters); }
        else { vertexHeight = quad.cornerHeights.w; vertexPosition = float3(minimumEastMeters, vertexHeight, minimumWorldSouthMeters); }
    } else if (faceSlot == 3u) {
        // North wall (-Z at minimumWorldSouthMeters): 0=bottomEast, 1=bottomWest, 2=topWest, 3=topEast
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(0.0, 0.52, -0.85));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
        if (cornerIndex == 0u) { vertexHeight = quad.cornerHeights.x; vertexPosition = float3(maximumEastMeters, vertexHeight, minimumWorldSouthMeters); }
        else if (cornerIndex == 1u) { vertexHeight = quad.cornerHeights.y; vertexPosition = float3(minimumEastMeters, vertexHeight, minimumWorldSouthMeters); }
        else if (cornerIndex == 2u) { vertexHeight = quad.cornerHeights.z; vertexPosition = float3(minimumEastMeters, vertexHeight, minimumWorldSouthMeters); }
        else { vertexHeight = quad.cornerHeights.w; vertexPosition = float3(maximumEastMeters, vertexHeight, minimumWorldSouthMeters); }
    } else {
        // South wall (+Z at maximumWorldSouthMeters): 0=bottomWest, 1=bottomEast, 2=topEast, 3=topWest
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(0.0, 0.52, 0.85));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
        if (cornerIndex == 0u) { vertexHeight = quad.cornerHeights.x; vertexPosition = float3(minimumEastMeters, vertexHeight, maximumWorldSouthMeters); }
        else if (cornerIndex == 1u) { vertexHeight = quad.cornerHeights.y; vertexPosition = float3(maximumEastMeters, vertexHeight, maximumWorldSouthMeters); }
        else if (cornerIndex == 2u) { vertexHeight = quad.cornerHeights.z; vertexPosition = float3(maximumEastMeters, vertexHeight, maximumWorldSouthMeters); }
        else { vertexHeight = quad.cornerHeights.w; vertexPosition = float3(minimumEastMeters, vertexHeight, maximumWorldSouthMeters); }
    }

    VertexOutput output;
    output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(vertexPosition, 1.0));
    output.normalDirection = vertexNormal;
    output.temperatureKelvin = vertexTemperature;
    output.elevationOffsetMeters = vertexHeight;
    output.materialTableIndex = materialTableIndex;
    output.ambientOcclusionFactor = ambientOcclusionFactor;
    output.cellCoordinate = kQuadTextureCoordinates[cornerIndex];
    output.smoothSurfaceFactor = (faceSlot == 5u) ? 1.0 : smoothSurfaceFactor;
    output.surfaceLocalPosition = vertexPosition;
    output.vertexMaterialColorAndEmissivity = float4(0.0, 0.0, 0.0, 0.0);
    return output;
}
