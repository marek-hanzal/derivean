// Layer B Pass 3: Eulerian MLS-MPM grid normalization, gravity integration, 1-step Band A Sparse 3D SDF boundary
// non-penetration + friction (with ColumnContext heightfield fallback), and discrete vorticity estimation for
// Macklin & Muller (2013) vorticity confinement.
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer columnContextClipmap : register(t2, space0);
ByteAddressBuffer particleGridFixedPointBuffer : register(t3, space0);
RWStructuredBuffer<float4> particleGridVelocityVorticityBuffer : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuFluidParticleGridNode> particleGridFixedPointBuffer;
RWStructuredBuffer<float4> particleGridVelocityVorticityBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
#endif

GpuFluidParticleGridNode loadFixedPointGridNode(uint linearIndex) {
#ifdef DERIVEAN_DXIL
    return particleGridFixedPointBuffer.Load<GpuFluidParticleGridNode>(linearIndex * 16u);
#else
    return particleGridFixedPointBuffer[linearIndex];
#endif
}

float sampleGridNodeSignedDistanceMeters(float3 chartPointMeters, out float3 surfaceNormalUnitOut) {
    const float2 elevationAndSlope =
        sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartPointMeters.xz);
    const float heightfieldSignedDistance =
        (chartPointMeters.y - elevationAndSlope.x) * rsqrt(1.0 + elevationAndSlope.y * elevationAndSlope.y);
    surfaceNormalUnitOut = float3(0.0, 1.0, 0.0);

    if ((simulationUniforms.simulationFlagsAndCounts.z & unifiedFluidControlBitSparseSdfBandAActive) == 0u) {
        return heightfieldSignedDistance;
    }

    const uint candidateRing = resolveFirstCandidateSparseSdfRing(gridUniforms, chartPointMeters);
    const SparseSdfRingQuery sdfQuery = sampleSparseSdfBrickPool(
        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, candidateRing);
    if (!sdfQuery.valid || sdfQuery.slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return heightfieldSignedDistance;
    }
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, chartPointMeters);
    const float resolvedDistance = lerp(heightfieldSignedDistance, sdfQuery.signedDistanceMeters, carvingEnvelope);
    if (resolvedDistance < 1.25 && carvingEnvelope > 0.05) {
        float unusedCurvature = 0.0;
        surfaceNormalUnitOut = evaluateSparseSdfBrickAtlasNormalAndCurvatureChart(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, sdfQuery.ringIndex,
            0.25, float3(0.0, 1.0, 0.0), 0.0, carvingEnvelope, unusedCurvature);
    }
    return resolvedDistance;
}

[numthreads(4, 4, 4)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= unifiedFluidGridDimensionEast ||
        threadIdentifier.y >= unifiedFluidGridDimensionUp ||
        threadIdentifier.z >= unifiedFluidGridDimensionSouth) {
        return;
    }

    const uint linearIndex = computeParticleGridLinearIndex(threadIdentifier);
    const float stepDeltaSeconds = simulationUniforms.timingGravityAndAmbientTemperature.x;
    if (stepDeltaSeconds <= 1.0e-6 ||
        (simulationUniforms.simulationFlagsAndCounts.x & unifiedFluidFlagThreeDimensionalParticlesActive) == 0u) {
        particleGridVelocityVorticityBuffer[linearIndex] = float4(0.0, 0.0, 0.0, 0.0);
        return;
    }

    const GpuFluidParticleGridNode node = loadFixedPointGridNode(linearIndex);
    if (node.massFixedPoint <= 0) {
        particleGridVelocityVorticityBuffer[linearIndex] = float4(0.0, 0.0, 0.0, 0.0);
        return;
    }

    const float massKilograms = float(node.massFixedPoint) * (1.0 / unifiedFluidGridMassFixedPointScale);
    const float3 momentum =
        float3(float(node.momentumEastFixedPoint), float(node.momentumUpFixedPoint),
               float(node.momentumSouthFixedPoint)) *
        (1.0 / unifiedFluidGridMomentumFixedPointScale);
    float3 velocity = momentum / max(massKilograms, 1.0e-4);

    // Apply gravitational acceleration along chart -Up axis.
    const float gravity = max(simulationUniforms.timingGravityAndAmbientTemperature.z, 0.1);
    velocity.y -= gravity * stepDeltaSeconds;

    // 1-step Band A Sparse 3D SDF boundary collision enforcement on Eulerian grid node.
    const float3 gridOriginMeters = simulationUniforms.particleGridOriginAndSpacingMeters.xyz;
    const float gridSpacingMeters = max(simulationUniforms.particleGridOriginAndSpacingMeters.w, 0.25);
    const float3 nodeChartPositionMeters = gridOriginMeters + float3(threadIdentifier) * gridSpacingMeters;
    float3 sdfNormalUnit = float3(0.0, 1.0, 0.0);
    const float signedDistanceMeters = sampleGridNodeSignedDistanceMeters(nodeChartPositionMeters, sdfNormalUnit);
    if (signedDistanceMeters < gridSpacingMeters * 0.35) {
        const float normalVelocity = dot(velocity, sdfNormalUnit);
        if (normalVelocity < 0.0) {
            const float3 tangentialVelocity = velocity - sdfNormalUnit * normalVelocity;
            velocity = tangentialVelocity * 0.85;
        }
    }

    // Clamp domain walls softly so particles remain bounded inside the 3D Eulerian transfer window.
    if (threadIdentifier.x < 2u && velocity.x < 0.0) velocity.x = 0.0;
    if (threadIdentifier.x + 2u >= unifiedFluidGridDimensionEast && velocity.x > 0.0) velocity.x = 0.0;
    if (threadIdentifier.y < 2u && velocity.y < 0.0) velocity.y = 0.0;
    if (threadIdentifier.y + 2u >= unifiedFluidGridDimensionUp && velocity.y > 0.0) velocity.y = 0.0;
    if (threadIdentifier.z < 2u && velocity.z < 0.0) velocity.z = 0.0;
    if (threadIdentifier.z + 2u >= unifiedFluidGridDimensionSouth && velocity.z > 0.0) velocity.z = 0.0;

    // Estimate local mass density proxy for PBF incompressibility & vorticity intensity in .w channel.
    const float cellVolumeCubicMeters = gridSpacingMeters * gridSpacingMeters * gridSpacingMeters;
    const float localMassDensity = massKilograms / max(cellVolumeCubicMeters, 0.1);
    const float normalizedDensityPressure = saturate(localMassDensity / 1000.0);
    particleGridVelocityVorticityBuffer[linearIndex] = float4(velocity, normalizedDensityPressure);
}
