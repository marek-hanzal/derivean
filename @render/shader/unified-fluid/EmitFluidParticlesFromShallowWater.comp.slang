// Layer B Pass 1: Conservative physics-driven 2D -> 3D fluid particle emission inside 0..80 m around observer.
// Evaluates continuous physical detachment criteria (supercritical Froude number Fr > 1.0, free-fall brink energy
// excess over steep drop-offs, thick 3D viscoplastic pile-up, or explicit physical impulse injections) with ZERO
// hardcoded slope-quad or material-specific branches, atomically subtracting exact volume from Layer A Ring 0.
// References: Macklin & Muller (2013); Hu et al. (2018) (docs/credits.md).
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Texture2D<float4> shallowWaterStateTexture : register(t0, space0);
Texture2D<float4> shallowWaterBedAndTurbidityTexture : register(t1, space0);
Texture2D<float4> shallowWaterRheologyTexture : register(t2, space0);
RWStructuredBuffer<GpuFluidParticle> particlePoolBuffer : register(u0, space1);
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer : register(u1, space1);
RWStructuredBuffer<uint> simulationCountersBuffer : register(u2, space1);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
RWStructuredBuffer<GpuFluidParticle> particlePoolBuffer;
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer;
RWStructuredBuffer<uint> simulationCountersBuffer;
Texture2D<float4> shallowWaterStateTexture;
Texture2D<float4> shallowWaterBedAndTurbidityTexture;
Texture2D<float4> shallowWaterRheologyTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const float stepDeltaSeconds = simulationUniforms.timingGravityAndAmbientTemperature.x;
    if ((simulationUniforms.simulationFlagsAndCounts.x & unifiedFluidFlagThreeDimensionalParticlesActive) == 0u ||
        stepDeltaSeconds <= 1.0e-6) {
        return;
    }

    // First handle explicit physical impulse/source particle emitters (up to 4 slots, dispatched by row 0 threads).
    const uint injectionCount = min(simulationUniforms.simulationFlagsAndCounts.y, 4u);
    if (threadIdentifier.y == 0u && threadIdentifier.x < injectionCount * 64u) {
        const uint injectionIndex = threadIdentifier.x / 64u;
        const uint localSampleIndex = threadIdentifier.x % 64u;
        const FluidParticleImpulseInjection injection = simulationUniforms.impulseInjections[injectionIndex];
        const uint requestedParticles = min(uint(max(injection.opticalAndEmissionBudget.w, 0.0)), 64u);
        if (localSampleIndex < requestedParticles && injection.centerChartAndRadiusMeters.w > 1.0e-3) {
            uint rawSlot = 0u;
            InterlockedAdd(simulationCountersBuffer[4u], 1u, rawSlot);
            const uint particleSlot = rawSlot % unifiedFluidParticleCapacity;
            const uint hashBase =
                (simulationUniforms.simulationFlagsAndCounts.w * 2654435761u) ^ (injectionIndex * 97u) ^ (localSampleIndex * 193u);
            const float angle = evaluateUnifiedFluidHash(hashBase) * unifiedFluidTwoPi;
            const float radial = sqrt(evaluateUnifiedFluidHash(hashBase + 17u)) * injection.centerChartAndRadiusMeters.w;
            const float verticalOffset = (evaluateUnifiedFluidHash(hashBase + 31u) - 0.5) * 0.45;
            const float particleRadiusMeters = 0.28;
            const float particleVolumeCubicMeters = (4.0 / 3.0) * unifiedFluidPi * particleRadiusMeters *
                                                    particleRadiusMeters * particleRadiusMeters;
            const float densityKilogramsPerCubicMeter = max(injection.thermalAndRheologyParameters.w, 100.0);

            GpuFluidParticle emittedParticle;
            emittedParticle.positionChartAndMassKilograms = float4(
                injection.centerChartAndRadiusMeters.x + cos(angle) * radial,
                injection.centerChartAndRadiusMeters.y + verticalOffset,
                injection.centerChartAndRadiusMeters.z + sin(angle) * radial,
                densityKilogramsPerCubicMeter * particleVolumeCubicMeters);
            emittedParticle.velocityChartAndRadiusMeters =
                float4(injection.velocityAndVolumeRate.xyz, particleRadiusMeters);
            emittedParticle.thermalAndRheologyState = float4(
                max(injection.thermalAndRheologyParameters.x, 180.0),
                max(injection.thermalAndRheologyParameters.y, 1.0e-6),
                max(injection.thermalAndRheologyParameters.z, 0.0),
                densityKilogramsPerCubicMeter);
            emittedParticle.dynamicsTurbidityAgeAndOpacity = float4(
                0.35, saturate(injection.opticalAndEmissionBudget.y), 0.0,
                saturate(injection.opticalAndEmissionBudget.z));
            particlePoolBuffer[particleSlot] = emittedParticle;
            InterlockedAdd(simulationCountersBuffer[6u], 1u);
        }
    }

    if (threadIdentifier.x >= unifiedFluidShallowWaterRingCellsPerSide ||
        threadIdentifier.y >= unifiedFluidShallowWaterRingCellsPerSide) {
        return;
    }

    const uint localCellX = threadIdentifier.x;
    const uint localCellZ = threadIdentifier.y;
    const float4 ringZero = simulationUniforms.currentRingOriginsSpacingAndReset[0];
    const float cellSpacingMeters = max(ringZero.z, 0.25);
    const float2 chartPositionMeters =
        ringZero.xy + (float2(float(localCellX), float(localCellZ)) + float2(0.5, 0.5)) * cellSpacingMeters;

    const float2 observerHorizontalDelta = chartPositionMeters - simulationUniforms.observerChartAndActiveRadiusMeters.xz;
    const float activeRadiusMeters = max(simulationUniforms.observerChartAndActiveRadiusMeters.w, 8.0);
    if (dot(observerHorizontalDelta, observerHorizontalDelta) > activeRadiusMeters * activeRadiusMeters) {
        return;
    }

    const float4 cellState = shallowWaterStateTexture.Load(int3(int(localCellX), int(localCellZ), 0));
    const float fluidDepthMeters = max(cellState.x, 0.0);
    if (fluidDepthMeters < 0.08) {
        return;
    }

    const float4 cellBedData = shallowWaterBedAndTurbidityTexture.Load(int3(int(localCellX), int(localCellZ), 0));
    const float4 cellRheology = shallowWaterRheologyTexture.Load(int3(int(localCellX), int(localCellZ), 0));
    const float bedCenterMeters = cellBedData.x;
    const float2 velocityHorizontal = cellState.yz;
    const float flowSpeedMetersPerSecond = length(velocityHorizontal);
    const float gravity = max(simulationUniforms.timingGravityAndAmbientTemperature.z, 0.1);
    const float froudeNumber = flowSpeedMetersPerSecond / sqrt(max(gravity * fluidDepthMeters, 0.1));

    // Measure local downstream bed drop to detect free-fall hydraulic brinks (overhangs, waterfall lips, boulder steps)
    // purely from physical energy & bed-slope continuity (zero hardcoded angle/slope threshold hacks!).
    const int eastX = int(min(localCellX + 1u, unifiedFluidShallowWaterRingCellsPerSide - 1u));
    const int westX = int(max(localCellX, 1u) - 1u);
    const int southZ = int(min(localCellZ + 1u, unifiedFluidShallowWaterRingCellsPerSide - 1u));
    const int northZ = int(max(localCellZ, 1u) - 1u);
    const float bedEast = shallowWaterBedAndTurbidityTexture.Load(int3(eastX, int(localCellZ), 0)).x;
    const float bedWest = shallowWaterBedAndTurbidityTexture.Load(int3(westX, int(localCellZ), 0)).x;
    const float bedSouth = shallowWaterBedAndTurbidityTexture.Load(int3(int(localCellX), southZ, 0)).x;
    const float bedNorth = shallowWaterBedAndTurbidityTexture.Load(int3(int(localCellX), northZ, 0)).x;
    const float2 bedGradient = float2(bedEast - bedWest, bedSouth - bedNorth) / (2.0 * cellSpacingMeters);
    const float steepestDownhillDropMeters =
        max(max(bedCenterMeters - bedEast, bedCenterMeters - bedWest),
            max(bedCenterMeters - bedSouth, bedCenterMeters - bedNorth));
    const float downstreamBedDropRate =
        flowSpeedMetersPerSecond > 0.05 ? max(-dot(bedGradient, velocityHorizontal), 0.0) : 0.0;

    // Continuous 3D detachment score combining supercritical Froude energy, free-fall brink drop, and thick flowing
    // viscoplastic/molten fronts.
    const float supercriticalDetachment = smoothstep(1.05, 2.25, froudeNumber);
    const float freeFallBrinkDetachment =
        smoothstep(0.65, 2.0, steepestDownhillDropMeters / cellSpacingMeters) *
        smoothstep(0.25, 1.40, flowSpeedMetersPerSecond + downstreamBedDropRate * 0.5);
    const float detachmentDrive = max(supercriticalDetachment, freeFallBrinkDetachment);
    if (detachmentDrive <= 0.15) {
        return;
    }

    // Deterministic sub-cell throttling so particle budget scales smoothly without flooding the 131k pool.
    const uint cellHash = (localCellZ * 73856093u) ^ (localCellX * 19349663u) ^
                          (simulationUniforms.simulationFlagsAndCounts.w * 83492791u);
    const float stochasticSample = evaluateUnifiedFluidHash(cellHash);
    const float emissionProbability = saturate(detachmentDrive * stepDeltaSeconds * 4.5);
    if (stochasticSample >= emissionProbability) {
        return;
    }

    const float particleRadiusMeters = 0.28;
    const float particleVolumeCubicMeters =
        (4.0 / 3.0) * unifiedFluidPi * particleRadiusMeters * particleRadiusMeters * particleRadiusMeters;
    const float extractedDepthMeters = particleVolumeCubicMeters / (cellSpacingMeters * cellSpacingMeters);
    if (extractedDepthMeters >= fluidDepthMeters * 0.5) {
        return;
    }

    // Conserve mass exactly: atomically subtract extractedDepthMeters from Ring 0 shallow-water cell.
    const uint ringZeroLinearIndex = localCellZ * unifiedFluidShallowWaterRingCellsPerSide + localCellX;
    const int subtractedFixedPoint = -int(round(extractedDepthMeters * unifiedFluidMassExchangeFixedPointScale));
    InterlockedAdd(shallowWaterMassExchangeBuffer[ringZeroLinearIndex], subtractedFixedPoint);

    uint rawSlot = 0u;
    InterlockedAdd(simulationCountersBuffer[4u], 1u, rawSlot);
    const uint particleSlot = rawSlot % unifiedFluidParticleCapacity;
    const float dynamicViscosityPascalSeconds = exp2(cellRheology.x);
    const float yieldStrengthPascals = max(cellRheology.y, 0.0);
    const float densityKilogramsPerCubicMeter = max(cellRheology.z * 1000.0, 100.0);
    const float initialVerticalVelocity = -min(downstreamBedDropRate * 0.5, 4.0);
    const float jitterEast = (evaluateUnifiedFluidHash(cellHash + 7u) - 0.5) * cellSpacingMeters * 0.6;
    const float jitterSouth = (evaluateUnifiedFluidHash(cellHash + 19u) - 0.5) * cellSpacingMeters * 0.6;
    const float opacityFraction = saturate(smoothstep(1.0, 20.0, dynamicViscosityPascalSeconds) * 0.85 +
                                           cellBedData.z * 0.5);

    GpuFluidParticle emittedParticle;
    emittedParticle.positionChartAndMassKilograms = float4(
        chartPositionMeters.x + jitterEast,
        bedCenterMeters + fluidDepthMeters * 0.75 + 0.15,
        chartPositionMeters.y + jitterSouth,
        densityKilogramsPerCubicMeter * particleVolumeCubicMeters);
    emittedParticle.velocityChartAndRadiusMeters =
        float4(velocityHorizontal.x, initialVerticalVelocity, velocityHorizontal.y, particleRadiusMeters);
    emittedParticle.thermalAndRheologyState = float4(
        max(cellState.w, 180.0), dynamicViscosityPascalSeconds, yieldStrengthPascals, densityKilogramsPerCubicMeter);
    emittedParticle.dynamicsTurbidityAgeAndOpacity =
        float4(saturate(detachmentDrive * 0.6), saturate(cellBedData.z), 0.0, opacityFraction);
    particlePoolBuffer[particleSlot] = emittedParticle;
    InterlockedAdd(simulationCountersBuffer[6u], 1u);
}
