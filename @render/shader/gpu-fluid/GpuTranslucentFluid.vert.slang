// Single-command indirect translucent water vertex shader (draw_count=1, first_instance=0) with live 3D two-scale
// JONSWAP + Stokes 2nd-order + trochoidal wave displacement and watertight skirt synchronization.
#include "gpu-fluid/GpuFluidCommon.slang"
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "gpu-fluid/GpuFluidOceanDisplacement.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "unified-fluid/UnifiedFluidWaveNormalHelpers.slang"

#ifdef DERIVEAN_DXIL
Sampler2D oceanWaveSwellFieldTexture : register(t0, space0) : register(s0, space0);
Sampler2D oceanWaveChopFieldTexture : register(t1, space0) : register(s1, space0);
Sampler2D shorelineWaveletFieldTexture : register(t2, space0) : register(s2, space0);
ByteAddressBuffer visibleFluidMeshletIndices : register(t3, space0);
ByteAddressBuffer fluidMeshletVertices : register(t4, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms : register(b1, space1);
ConstantBuffer<UnifiedFluidSamplingUniforms> unifiedFluidUniforms : register(b2, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 1)]] ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms;
[[vk::binding(2, 1)]] ConstantBuffer<UnifiedFluidSamplingUniforms> unifiedFluidUniforms;
[[vk::binding(3, 0)]] StructuredBuffer<uint> visibleFluidMeshletIndices;
[[vk::binding(4, 0)]] StructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices;
[[vk::binding(0, 0)]] Sampler2D oceanWaveSwellFieldTexture;
[[vk::binding(1, 0)]] Sampler2D oceanWaveChopFieldTexture;
[[vk::binding(2, 0)]] Sampler2D shorelineWaveletFieldTexture;
#endif

uint loadVisibleFluidMeshletIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return visibleFluidMeshletIndices.Load(slotIndex * 4u);
#else
    return visibleFluidMeshletIndices[slotIndex];
#endif
}

GpuFluidMeshletVertex loadTranslucentFluidMeshletVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return fluidMeshletVertices.Load<GpuFluidMeshletVertex>(linearVertexIndex * gpuFluidMeshletVertexByteStride);
#else
    return fluidMeshletVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
ArchetypeFluidVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                      uint instanceIdentifier : SV_InstanceID) {
    const uint meshletIndex =
        loadVisibleFluidMeshletIndex(passUniforms.viewportSizeAndOffsets.x + instanceIdentifier);
    const uint baseVertexOffset = meshletIndex * gpuTerrainMeshletTotalVertexCount;
    uint resolvedLocalVertex = vertexIdentifier;
    float skirtDropMeters = 0.0;
    if (vertexIdentifier >= gpuTerrainMeshletSurfaceVertexCount) {
        const float skirtBottomElevation =
            loadTranslucentFluidMeshletVertex(baseVertexOffset + vertexIdentifier).chartPositionAndDepthMeters.y;
        resolvedLocalVertex =
            resolveTerrainMeshletSkirtTopVertex(vertexIdentifier - gpuTerrainMeshletSurfaceVertexCount);
        const float topElevation =
            loadTranslucentFluidMeshletVertex(baseVertexOffset + resolvedLocalVertex).chartPositionAndDepthMeters.y;
        skirtDropMeters = max(topElevation - skirtBottomElevation, 0.0);
    }
    const GpuFluidMeshletVertex vertex = loadTranslucentFluidMeshletVertex(baseVertexOffset + resolvedLocalVertex);
    float4 chartNormalAndTemperatureKelvin;
    float4 meltIcePresenceAndVelocity;
    float4 opticalAbsorptionAndCrustSkin;
    float4 oceanWaveStateAndDirectionChart;
    float4 flowDynamicsChannels;
    float estuaryPlumeTurbidity;
    float terrestrialFluidFraction;
    unpackGpuFluidMeshletVertexAttributes(vertex, chartNormalAndTemperatureKelvin, meltIcePresenceAndVelocity,
                                          opticalAbsorptionAndCrustSkin, oceanWaveStateAndDirectionChart);
    unpackGpuFluidMeshletFlowDynamics(vertex, flowDynamicsChannels, estuaryPlumeTurbidity, terrestrialFluidFraction);
    float waveletDomainWeight = 0.0;
    const float4 shorelineWaveletSample = sampleShorelineWaveletField(
        shorelineWaveletFieldTexture, unifiedFluidUniforms, vertex.chartPositionAndDepthMeters.xz, waveletDomainWeight);
    return buildDisplacedTranslucentFluidVertexOutput(
        oceanWaveSwellFieldTexture,
        oceanWaveChopFieldTexture,
        vertex.chartPositionAndDepthMeters,
        chartNormalAndTemperatureKelvin,
        meltIcePresenceAndVelocity,
        opticalAbsorptionAndCrustSkin,
        oceanWaveStateAndDirectionChart,
        uniforms,
        skirtDropMeters,
        flowDynamicsChannels,
        estuaryPlumeTurbidity,
        terrestrialFluidFraction,
        shorelineWaveletSample.x);
}
