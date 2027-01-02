// Layer B Pass 0: Selectively clears the 64x32x64 fixed-point MLS-MPM Eulerian grid, resets per-step indirect draw
// and volume conservation counters, zeroes 2D<->3D mass-exchange cells on reset, and initializes particle pool slots
// cleanly on cold resets without wiping live particle counters when Layer A steps independently.
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<GpuFluidParticleGridNode> particleGridFixedPointBuffer : register(u0, space1);
RWStructuredBuffer<float4> particleGridVelocityVorticityBuffer : register(u1, space1);
RWStructuredBuffer<uint> simulationCountersBuffer : register(u2, space1);
RWStructuredBuffer<GpuFluidParticle> particlePoolBuffer : register(u3, space1);
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer : register(u4, space1);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
RWStructuredBuffer<GpuFluidParticleGridNode> particleGridFixedPointBuffer;
RWStructuredBuffer<float4> particleGridVelocityVorticityBuffer;
RWStructuredBuffer<uint> simulationCountersBuffer;
RWStructuredBuffer<GpuFluidParticle> particlePoolBuffer;
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer;
#endif

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint nodeIndex = threadIdentifier.x;
    const uint controlBits = simulationUniforms.simulationFlagsAndCounts.z;
    const bool coldParticleReset = (controlBits & unifiedFluidControlBitColdParticleReset) != 0u;
    const bool clearParticleGridAndCounters =
        (controlBits & unifiedFluidControlBitClearParticleGridAndCounters) != 0u;
    const bool clearMassExchangeBuffer =
        (controlBits & unifiedFluidControlBitClearMassExchangeBuffer) != 0u || coldParticleReset;

    if (clearParticleGridAndCounters && nodeIndex < unifiedFluidGridTotalNodeCount) {
        GpuFluidParticleGridNode zeroNode;
        zeroNode.massFixedPoint = 0;
        zeroNode.momentumEastFixedPoint = 0;
        zeroNode.momentumUpFixedPoint = 0;
        zeroNode.momentumSouthFixedPoint = 0;
        particleGridFixedPointBuffer[nodeIndex] = zeroNode;
        particleGridVelocityVorticityBuffer[nodeIndex] = float4(0.0, 0.0, 0.0, 0.0);
    }

    if (coldParticleReset && nodeIndex < unifiedFluidParticleCapacity) {
        GpuFluidParticle inactiveParticle;
        inactiveParticle.positionChartAndMassKilograms = float4(0.0, 0.0, 0.0, 0.0);
        inactiveParticle.velocityChartAndRadiusMeters = float4(0.0, 0.0, 0.0, 0.28);
        inactiveParticle.thermalAndRheologyState = float4(288.15, 1.0e-3, 0.0, 1000.0);
        inactiveParticle.dynamicsTurbidityAgeAndOpacity = float4(0.0, 0.0, 0.0, 0.0);
        particlePoolBuffer[nodeIndex] = inactiveParticle;
    }

    const uint ringZeroCellCount =
        unifiedFluidShallowWaterRingCellsPerSide * unifiedFluidShallowWaterRingCellsPerSide;
    if (clearMassExchangeBuffer && nodeIndex < ringZeroCellCount) {
        shallowWaterMassExchangeBuffer[nodeIndex] = 0;
    }

    if (nodeIndex == 0u) {
        if (clearParticleGridAndCounters) {
            // SDL_GPUIndirectDrawCommand: 6 vertices per camera-facing sphere impostor quad, instance_count in G2P.
            simulationCountersBuffer[0u] = 6u;
            simulationCountersBuffer[1u] = 0u;
            simulationCountersBuffer[2u] = 0u;
            simulationCountersBuffer[3u] = 0u;
            if (coldParticleReset) {
                simulationCountersBuffer[4u] = 0u;
            }
            simulationCountersBuffer[5u] = 0u;
            simulationCountersBuffer[6u] = 0u;
            simulationCountersBuffer[7u] = 0u;
            simulationCountersBuffer[9u] = 0u;
        }
        simulationCountersBuffer[8u] = 0u;
    }
}
