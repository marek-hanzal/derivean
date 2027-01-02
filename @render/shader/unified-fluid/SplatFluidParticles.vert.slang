// Layer C Pass 1 Vertex Shader: Expands each active compacted 3D fluid particle into a camera-facing analytic sphere
// impostor quad via single-command GPU indirect draw (6 vertices x activeParticleCount).
#include "gpu-fluid/GpuFluidCommon.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer activeParticleIndicesBuffer : register(t0, space0);
ByteAddressBuffer particlePoolBuffer : register(t1, space0);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space1);
#else
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
StructuredBuffer<uint> activeParticleIndicesBuffer;
StructuredBuffer<GpuFluidParticle> particlePoolBuffer;
#endif

struct FluidParticleSplatVertexOutput {
    precise float4 clipPosition : SV_Position;
    float2 billboardCoordinate : TEXCOORD0;
    float3 centerEyeRelativeMeters : TEXCOORD1;
    // x: particleRadiusMeters, y: centerLinearDepthMeters, z: temperatureKilokelvin, w: opacityFraction.
    float4 sphereMetricsAndThermal : TEXCOORD2;
    // x: vorticityAeration, y: turbidityFraction, z: nearPlaneMeters, w: farPlaneMeters.
    float4 dynamicsAndProjection : TEXCOORD3;
};

uint loadActiveFluidParticleIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return activeParticleIndicesBuffer.Load(slotIndex * 4u);
#else
    return activeParticleIndicesBuffer[slotIndex];
#endif
}

GpuFluidParticle loadSplatFluidParticle(uint particleIndex) {
#ifdef DERIVEAN_DXIL
    return particlePoolBuffer.Load<GpuFluidParticle>(particleIndex * 64u);
#else
    return particlePoolBuffer[particleIndex];
#endif
}

[shader("vertex")]
FluidParticleSplatVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                          uint instanceIdentifier : SV_InstanceID) {
    static const float2 quadCorners[6] = {
        float2(-1.0, -1.0), float2(1.0, -1.0), float2(1.0, 1.0),
        float2(-1.0, -1.0), float2(1.0, 1.0),  float2(-1.0, 1.0),
    };
    const float2 cornerCoordinate = quadCorners[min(vertexIdentifier, 5u)];
    const uint particleIndex = loadActiveFluidParticleIndex(instanceIdentifier);
    const GpuFluidParticle particle = loadSplatFluidParticle(particleIndex);

    const float3 chartPositionMeters = particle.positionChartAndMassKilograms.xyz;
    const float particleRadiusMeters = max(particle.velocityChartAndRadiusMeters.w, 0.10);
    const ArchetypeFluidGnomonicProjection projected = evaluateArchetypeFluidGnomonicProjection(
        chartPositionMeters.xz, chartPositionMeters.y, surfaceUniforms.eyeMetersAndRadius);

    const float3 cameraLookUnit = normalize(cameraFrame.viewLookAndNearPlaneMeters.xyz);
    const float3 cameraRightUnit = normalize(cameraFrame.viewRightScaledAndFarPlaneMeters.xyz);
    const float3 cameraUpUnit = normalize(cameraFrame.viewUpScaledAndReserved.xyz);
    const float centerLinearDepthMeters = dot(projected.eyeRelativePointMeters, cameraLookUnit);

    FluidParticleSplatVertexOutput output;
    if (particle.positionChartAndMassKilograms.w <= 1.0e-5 ||
        centerLinearDepthMeters <= cameraFrame.viewLookAndNearPlaneMeters.w) {
        output.clipPosition = float4(0.0, 0.0, -2.0, 1.0);
        output.billboardCoordinate = float2(0.0, 0.0);
        output.centerEyeRelativeMeters = float3(0.0, 0.0, 0.0);
        output.sphereMetricsAndThermal = float4(0.0, 0.0, 0.0, 0.0);
        output.dynamicsAndProjection = float4(0.0, 0.0, 0.1, 100000.0);
        return output;
    }

    const float expandedRadiusMeters = particleRadiusMeters * 1.18;
    const float3 cornerEyeRelativeMeters =
        projected.eyeRelativePointMeters +
        (cameraRightUnit * cornerCoordinate.x + cameraUpUnit * cornerCoordinate.y) * expandedRadiusMeters;

    output.clipPosition = mul(surfaceUniforms.viewProjection, float4(cornerEyeRelativeMeters, 1.0));
    output.billboardCoordinate = cornerCoordinate * 1.18;
    output.centerEyeRelativeMeters = projected.eyeRelativePointMeters;
    output.sphereMetricsAndThermal = float4(
        particleRadiusMeters, centerLinearDepthMeters, particle.thermalAndRheologyState.x * 0.001,
        saturate(particle.dynamicsTurbidityAgeAndOpacity.w));
    output.dynamicsAndProjection = float4(
        saturate(particle.dynamicsTurbidityAgeAndOpacity.x), saturate(particle.dynamicsTurbidityAgeAndOpacity.y),
        cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);
    return output;
}
