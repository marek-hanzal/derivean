#include "world/WorldSurfaceVertex.slang"

#include "world/SurfaceRenderQuadCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceVertexUniforms> uniforms : register(b0, space1);
StructuredBuffer<SurfaceRenderQuad> visibleQuads : register(t0, space0);
#else
ConstantBuffer<SurfaceVertexUniforms> uniforms;
StructuredBuffer<SurfaceRenderQuad> visibleQuads;
#endif

float3 unpackNormalXZ16(uint packed16) {
    const float nx = (float(packed16 & 255u) / 255.0) * 2.0 - 1.0;
    const float nz = (float((packed16 >> 8u) & 255u) / 255.0) * 2.0 - 1.0;
    const float ny = sqrt(max(1.0 - nx * nx - nz * nz, 1.0e-4));
    return normalize(float3(nx, ny, nz));
}

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const uint quadIndex = vertexIdentifier / 6u;

    if (quadIndex >= uniforms.maximumQuadCapacity) {
        VertexOutput degenerateOutput;
        degenerateOutput.clipPosition = float4(0.0, 0.0, 0.0, 0.0);
        degenerateOutput.normalDirection = float3(0.0, 1.0, 0.0);
        degenerateOutput.temperatureKelvinOrHorizonColumnEnthalpy = 2250.0;
        degenerateOutput.elevationOffsetMeters = 0.0;
        degenerateOutput.materialTableIndex = 83.0;
        degenerateOutput.ambientOcclusionFactor = 1.0;
        degenerateOutput.cellCoordinate = float2(0.5, 0.5);
        degenerateOutput.smoothSurfaceFactor = 1.0;
        degenerateOutput.surfaceLocalPosition = float3(0.0, 0.0, 0.0);
        degenerateOutput.orbitalOpticsOrHorizonWeightsAndDepth = float4(0.0, 0.0, 0.0, 0.0);
        degenerateOutput.packedHorizonMaterialIndices = 0u;
        return degenerateOutput;
    }

    const SurfaceRenderQuad quad = visibleQuads[quadIndex];
    const float smoothSurfaceFactor = asfloat(quad.normalsAndMeta.z);
    const uint packedMeta = quad.normalsAndMeta.w;
    const float topAmbientOcclusion = float(packedMeta & 255u) / 255.0;
    const uint faceSlot = surfaceQuadFaceSlot(quad);
    const float materialTableIndex = float(packedMeta >> 11u);

    const uint cornerIndex = surfaceQuadCornerIndex(vertexIdentifier);
    static const float2 kQuadTextureCoordinates[4] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    const float3 vertexPosition = surfaceQuadVertexPosition(quad, faceSlot, cornerIndex);
    float3 vertexNormal = float3(0.0, 1.0, 0.0);
    float vertexTemperature = quad.cornerTemperatures.x;
    float ambientOcclusionFactor = topAmbientOcclusion;

    if (faceSlot == 0u || faceSlot == 5u) {
        // Top voxel face (faceSlot 0) or Distant Horizons continuous smooth terrain quad (faceSlot 5):
        // corners 0=SW(minE,maxS), 1=SE(maxE,maxS), 2=NE(maxE,minS), 3=NW(minE,minS) carry exact shared
        // heights, temperatures, and Phong-interpolated slope normals (#108).
        const uint cornerPackedN[4] = {
            quad.normalsAndMeta.x & 0xFFFFu,
            quad.normalsAndMeta.x >> 16u,
            quad.normalsAndMeta.y & 0xFFFFu,
            quad.normalsAndMeta.y >> 16u,
        };
        vertexTemperature = quad.cornerTemperatures[cornerIndex];
        vertexNormal = unpackNormalXZ16(cornerPackedN[cornerIndex]);
    } else if (faceSlot == 1u) {
        // East wall (+X at maximumEastMeters): 0=bottomSouth, 1=bottomNorth, 2=topNorth, 3=topSouth
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(0.85, 0.52, 0.0));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
    } else if (faceSlot == 2u) {
        // West wall (-X at minimumEastMeters): 0=bottomNorth, 1=bottomSouth, 2=topSouth, 3=topNorth
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(-0.85, 0.52, 0.0));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
    } else if (faceSlot == 3u) {
        // North wall (-Z at minimumWorldSouthMeters): 0=bottomEast, 1=bottomWest, 2=topWest, 3=topEast
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(0.0, 0.52, -0.85));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
    } else {
        // South wall (+Z at maximumWorldSouthMeters): 0=bottomWest, 1=bottomEast, 2=topEast, 3=topWest
        const bool isSmoothSkirt = (quad.normalsAndMeta.y != 0u);
        vertexNormal = isSmoothSkirt ? unpackNormalXZ16(quad.normalsAndMeta.x & 0xFFFFu) : normalize(float3(0.0, 0.52, 0.85));
        ambientOcclusionFactor = (isSmoothSkirt || cornerIndex >= 2u) ? topAmbientOcclusion : (topAmbientOcclusion - 0.06);
    }

    VertexOutput output;
    output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(vertexPosition, 1.0));
    output.normalDirection = vertexNormal;
    output.temperatureKelvinOrHorizonColumnEnthalpy = vertexTemperature;
    output.elevationOffsetMeters = vertexPosition.y;
    output.materialTableIndex = materialTableIndex;
    output.ambientOcclusionFactor = ambientOcclusionFactor;
    output.cellCoordinate = kQuadTextureCoordinates[cornerIndex];
    output.smoothSurfaceFactor = (faceSlot == 5u) ? 1.0 : smoothSurfaceFactor;
    output.surfaceLocalPosition = vertexPosition;
    output.orbitalOpticsOrHorizonWeightsAndDepth = float4(0.0, 0.0, 0.0, 0.0);
    output.packedHorizonMaterialIndices = 0u;
    return output;
}
