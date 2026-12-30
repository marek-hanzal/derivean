#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<DynamicSurfaceVoxelBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer dynamicVoxels : register(t0, space0);
ByteAddressBuffer boulderVertices : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<DynamicSurfaceVoxelBatchUniforms> batchUniforms;
StructuredBuffer<float4> dynamicVoxels;
StructuredBuffer<float4> boulderVertices;
#endif

float4 loadDynamicVoxelWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return dynamicVoxels.Load<float4>(wordIndex * 16u);
#else
    return dynamicVoxels[wordIndex];
#endif
}

float4 loadBoulderVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return boulderVertices.Load<float4>(wordIndex * 16u);
#else
    return boulderVertices[wordIndex];
#endif
}

// Shadow-cascade vertex pull shader for dynamic surface voxel boulders.
// Shares evaluateDynamicVoxelVertexTransform bit-for-bit with DynamicSurfaceVoxelVisibility.vert.slang.
[shader("vertex")]
DynamicSurfaceVoxelVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint instanceIndex = batchUniforms.firstInstanceOffset + instanceIdentifier;
    const uint recordBase = 4u * instanceIndex;
    const uint vertexWordBase = 2u * vertexIdentifier;

    const DynamicSurfaceVoxelEvaluatedVertex evaluated = evaluateDynamicVoxelVertexTransform(
        loadDynamicVoxelWord(recordBase), loadDynamicVoxelWord(recordBase + 1u),
        loadDynamicVoxelWord(recordBase + 2u), loadDynamicVoxelWord(recordBase + 3u),
        loadBoulderVertexWord(vertexWordBase), loadBoulderVertexWord(vertexWordBase + 1u));

    DynamicSurfaceVoxelVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(evaluated.eyeRelativePositionMeters, 1.0));
    output.surfaceNormal = evaluated.rotatedNormalUnit;
    output.surfaceOffsetFromEyeMeters = evaluated.eyeRelativePositionMeters;
    output.matteAlbedo = evaluated.matteAlbedo;
    output.emissionRadianceAndTemperature = float4(
        computePhysicalBlackbodyLinearColor(evaluated.temperatureKelvin) * referenceSilicateThermalEmissivity,
        evaluated.temperatureKelvin);
    output.localObjectPositionMeters = evaluated.localObjectPositionMeters;
    output.materialSeed = evaluated.materialSeed;
    return output;
}
