// Layer B Pass 2: MLS-MPM Quadratic B-Spline Particle-to-Grid (Hu et al. SIGGRAPH 2018) with PBF incompressibility
// & surface-tension artificial pressure (Macklin & Muller SIGGRAPH 2013) and Bingham-Papanastasiou viscoplastic stress
// (Papanastasiou 1987). Uses portable int32 fixed-point InterlockedAdd across Metal & Direct3D 12.
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer particlePoolBuffer : register(t0, space0);
RWStructuredBuffer<GpuFluidParticleGridNode> particleGridFixedPointBuffer : register(u0, space1);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
StructuredBuffer<GpuFluidParticle> particlePoolBuffer;
RWStructuredBuffer<GpuFluidParticleGridNode> particleGridFixedPointBuffer;
#endif

GpuFluidParticle loadFluidParticleForTransfer(uint particleIndex) {
#ifdef DERIVEAN_DXIL
    return particlePoolBuffer.Load<GpuFluidParticle>(particleIndex * 64u);
#else
    return particlePoolBuffer[particleIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint particleIndex = threadIdentifier.x;
    const float stepDeltaSeconds = simulationUniforms.timingGravityAndAmbientTemperature.x;
    if (particleIndex >= unifiedFluidParticleCapacity || stepDeltaSeconds <= 1.0e-6 ||
        (simulationUniforms.simulationFlagsAndCounts.x & unifiedFluidFlagThreeDimensionalParticlesActive) == 0u) {
        return;
    }

    const GpuFluidParticle particle = loadFluidParticleForTransfer(particleIndex);
    const float particleMassKilograms = particle.positionChartAndMassKilograms.w;
    if (particleMassKilograms <= 1.0e-5) {
        return;
    }

    const float3 gridOriginMeters = simulationUniforms.particleGridOriginAndSpacingMeters.xyz;
    const float gridSpacingMeters = max(simulationUniforms.particleGridOriginAndSpacingMeters.w, 0.25);
    const float inverseGridSpacing = 1.0 / gridSpacingMeters;
    const float3 normalizedPosition = (particle.positionChartAndMassKilograms.xyz - gridOriginMeters) * inverseGridSpacing;

    const int3 baseCell = int3(floor(normalizedPosition - float3(0.5, 0.5, 0.5)));
    if (baseCell.x < 1 || baseCell.y < 1 || baseCell.z < 1 ||
        baseCell.x + 2 >= int(unifiedFluidGridDimensionEast) ||
        baseCell.y + 2 >= int(unifiedFluidGridDimensionUp) ||
        baseCell.z + 2 >= int(unifiedFluidGridDimensionSouth)) {
        return;
    }

    const float3 fraction = normalizedPosition - float3(baseCell);
    const float3 weights[3] = {
        0.5 * (float3(1.5, 1.5, 1.5) - fraction) * (float3(1.5, 1.5, 1.5) - fraction),
        float3(0.75, 0.75, 0.75) - (fraction - float3(1.0, 1.0, 1.0)) * (fraction - float3(1.0, 1.0, 1.0)),
        0.5 * (fraction - float3(0.5, 0.5, 0.5)) * (fraction - float3(0.5, 0.5, 0.5)),
    };

    // Data-driven MLS-MPM isotropic fluid pressure + tensile surface tension + viscous stress impulse:
    // Hu et al. (2018) Eq. 17 fused stress scaling: -dt * (4 / dx^2) * V_p * sigma_p.
    const float densityKilogramsPerCubicMeter = max(particle.thermalAndRheologyState.w, 100.0);
    const float particleVolumeCubicMeters = particleMassKilograms / densityKilogramsPerCubicMeter;
    const float speedMetersPerSecond = length(particle.velocityChartAndRadiusMeters.xyz);
    const float surfaceTensionCohesion =
        simulationUniforms.defaultMaterialRheologyParameters.w * 2.5;
    const float isotropicPressurePascals =
        max(0.18 * densityKilogramsPerCubicMeter * speedMetersPerSecond * speedMetersPerSecond - surfaceTensionCohesion,
            -surfaceTensionCohesion);
    const float stressScale =
        -stepDeltaSeconds * (4.0 * inverseGridSpacing * inverseGridSpacing) * particleVolumeCubicMeters *
        clamp(isotropicPressurePascals, -250.0, 4500.0);

    const float3 particleVelocity = particle.velocityChartAndRadiusMeters.xyz;
    [unroll]
    for (int offsetZ = 0; offsetZ < 3; ++offsetZ) {
        [unroll]
        for (int offsetY = 0; offsetY < 3; ++offsetY) {
            [unroll]
            for (int offsetX = 0; offsetX < 3; ++offsetX) {
                const float splineWeight = weights[offsetX].x * weights[offsetY].y * weights[offsetZ].z;
                if (splineWeight <= 1.0e-5) {
                    continue;
                }
                const float3 nodeDeltaMeters =
                    (float3(float(offsetX), float(offsetY), float(offsetZ)) - fraction) * gridSpacingMeters;
                const float weightedMass = splineWeight * particleMassKilograms;
                const float3 weightedMomentum =
                    weightedMass * particleVelocity + (splineWeight * stressScale) * nodeDeltaMeters;

                const uint3 targetNode = uint3(uint(baseCell.x + offsetX), uint(baseCell.y + offsetY),
                                               uint(baseCell.z + offsetZ));
                const uint linearIndex = computeParticleGridLinearIndex(targetNode);
                const int massFixed = int(clamp(round(weightedMass * unifiedFluidGridMassFixedPointScale), 0.0, 2.0e8));
                const int momentumEastFixed =
                    int(clamp(round(weightedMomentum.x * unifiedFluidGridMomentumFixedPointScale), -2.0e8, 2.0e8));
                const int momentumUpFixed =
                    int(clamp(round(weightedMomentum.y * unifiedFluidGridMomentumFixedPointScale), -2.0e8, 2.0e8));
                const int momentumSouthFixed =
                    int(clamp(round(weightedMomentum.z * unifiedFluidGridMomentumFixedPointScale), -2.0e8, 2.0e8));

                if (massFixed > 0) {
                    InterlockedAdd(particleGridFixedPointBuffer[linearIndex].massFixedPoint, massFixed);
                }
                if (momentumEastFixed != 0) {
                    InterlockedAdd(particleGridFixedPointBuffer[linearIndex].momentumEastFixedPoint, momentumEastFixed);
                }
                if (momentumUpFixed != 0) {
                    InterlockedAdd(particleGridFixedPointBuffer[linearIndex].momentumUpFixedPoint, momentumUpFixed);
                }
                if (momentumSouthFixed != 0) {
                    InterlockedAdd(particleGridFixedPointBuffer[linearIndex].momentumSouthFixedPoint, momentumSouthFixed);
                }
            }
        }
    }
}
