// Cohesion note (313 lines): Layer B Pass 4 MLS-MPM Quadratic B-Spline Grid-to-Particle gather (Hu et al. SIGGRAPH 2018),
// XSPH viscous damping, Bingham-Papanastasiou yield arrest, Macklin & Muller (2013) vorticity confinement, exact 1-step
// per-particle Band A Sparse 3D SDF collision with 4-tap tetrahedron normal, radiative thermal cooling, conservative
// 3D -> 2D plunge-pool re-absorption back into Ring 0, and GPU indirect draw list compaction for Layer C Narrow-Range.
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
Texture2D<float4> shallowWaterStateTexture : register(t2, space0);
Texture2D<float4> shallowWaterBedAndTurbidityTexture : register(t3, space0);
ByteAddressBuffer columnContextClipmap : register(t4, space0);
ByteAddressBuffer particleGridVelocityVorticityBuffer : register(t5, space0);
RWStructuredBuffer<GpuFluidParticle> particlePoolBuffer : register(u0, space1);
RWStructuredBuffer<uint> activeParticleIndicesBuffer : register(u1, space1);
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer : register(u2, space1);
RWStructuredBuffer<uint> simulationCountersBuffer : register(u3, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<float4> particleGridVelocityVorticityBuffer;
RWStructuredBuffer<GpuFluidParticle> particlePoolBuffer;
RWStructuredBuffer<uint> activeParticleIndicesBuffer;
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer;
RWStructuredBuffer<uint> simulationCountersBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
Texture2D<float4> shallowWaterStateTexture;
Texture2D<float4> shallowWaterBedAndTurbidityTexture;
#endif

float4 loadGridVelocityVorticity(uint linearIndex) {
#ifdef DERIVEAN_DXIL
    return particleGridVelocityVorticityBuffer.Load<float4>(linearIndex * 16u);
#else
    return particleGridVelocityVorticityBuffer[linearIndex];
#endif
}

float evaluateParticleCollisionSignedDistanceMeters(float3 chartPointMeters, out float3 normalChartUnitOut) {
    const float2 elevationAndSlope =
        sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartPointMeters.xz);
    const float heightfieldDistance =
        (chartPointMeters.y - elevationAndSlope.x) * rsqrt(1.0 + elevationAndSlope.y * elevationAndSlope.y);
    const float epsilonMeters = 0.5;
    const float elevationEast =
        sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartPointMeters.xz + float2(epsilonMeters, 0.0)).x;
    const float elevationSouth =
        sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartPointMeters.xz + float2(0.0, epsilonMeters)).x;
    const float3 heightfieldNormalUnit =
        normalize(float3(-(elevationEast - elevationAndSlope.x) / epsilonMeters, 1.0,
                         -(elevationSouth - elevationAndSlope.x) / epsilonMeters));
    normalChartUnitOut = heightfieldNormalUnit;

    if ((simulationUniforms.simulationFlagsAndCounts.z & unifiedFluidControlBitSparseSdfBandAActive) == 0u) {
        return heightfieldDistance;
    }

    const uint candidateRing = resolveFirstCandidateSparseSdfRing(gridUniforms, chartPointMeters);
    const SparseSdfRingQuery sdfQuery = sampleSparseSdfBrickPool(
        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, candidateRing);
    if (!sdfQuery.valid || sdfQuery.slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return heightfieldDistance;
    }
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, chartPointMeters);
    const float resolvedDistance = lerp(heightfieldDistance, sdfQuery.signedDistanceMeters, carvingEnvelope);
    if (resolvedDistance < 1.0 && carvingEnvelope > 0.05) {
        float unusedCurvature = 0.0;
        normalChartUnitOut = evaluateSparseSdfBrickAtlasNormalAndCurvatureChart(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, sdfQuery.ringIndex,
            0.15, heightfieldNormalUnit, 0.0, carvingEnvelope, unusedCurvature);
    }
    return resolvedDistance;
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint particleIndex = threadIdentifier.x;
    if (particleIndex >= unifiedFluidParticleCapacity ||
        (simulationUniforms.simulationFlagsAndCounts.x & unifiedFluidFlagThreeDimensionalParticlesActive) == 0u) {
        return;
    }

    GpuFluidParticle particle = particlePoolBuffer[particleIndex];
    const float particleMassKilograms = particle.positionChartAndMassKilograms.w;
    if (particleMassKilograms <= 1.0e-5) {
        return;
    }

    const float stepDeltaSeconds = simulationUniforms.timingGravityAndAmbientTemperature.x;
    const float densityKilogramsPerCubicMeter = max(particle.thermalAndRheologyState.w, 100.0);
    const float particleVolumeCubicMeters = particleMassKilograms / densityKilogramsPerCubicMeter;

    if (stepDeltaSeconds > 1.0e-6) {
        const float3 gridOriginMeters = simulationUniforms.particleGridOriginAndSpacingMeters.xyz;
        const float gridSpacingMeters = max(simulationUniforms.particleGridOriginAndSpacingMeters.w, 0.25);
        const float inverseGridSpacing = 1.0 / gridSpacingMeters;
        float3 positionMeters = particle.positionChartAndMassKilograms.xyz;
        float3 velocityMetersPerSecond = particle.velocityChartAndRadiusMeters.xyz;
        const float particleRadiusMeters = max(particle.velocityChartAndRadiusMeters.w, 0.10);
        const float gravity = max(simulationUniforms.timingGravityAndAmbientTemperature.z, 0.1);

        // Quadratic B-spline Grid-to-Particle velocity gather + local curl vorticity estimate.
        const float3 normalizedPosition = (positionMeters - gridOriginMeters) * inverseGridSpacing;
        const int3 baseCell = int3(floor(normalizedPosition - float3(0.5, 0.5, 0.5)));
        float3 gatheredGridVelocity = velocityMetersPerSecond + float3(0.0, -gravity * stepDeltaSeconds, 0.0);
        float gatheredDensityProxy = 0.0;
        float3 curlVelocityEstimate = float3(0.0, 0.0, 0.0);

        if (baseCell.x >= 1 && baseCell.y >= 1 && baseCell.z >= 1 &&
            baseCell.x + 2 < int(unifiedFluidGridDimensionEast) &&
            baseCell.y + 2 < int(unifiedFluidGridDimensionUp) &&
            baseCell.z + 2 < int(unifiedFluidGridDimensionSouth)) {
            const float3 fraction = normalizedPosition - float3(baseCell);
            const float3 weights[3] = {
                0.5 * (float3(1.5, 1.5, 1.5) - fraction) * (float3(1.5, 1.5, 1.5) - fraction),
                float3(0.75, 0.75, 0.75) - (fraction - float3(1.0, 1.0, 1.0)) * (fraction - float3(1.0, 1.0, 1.0)),
                0.5 * (fraction - float3(0.5, 0.5, 0.5)) * (fraction - float3(0.5, 0.5, 0.5)),
            };
            float3 velocitySum = float3(0.0, 0.0, 0.0);
            float weightSum = 0.0;
            [unroll]
            for (int offsetZ = 0; offsetZ < 3; ++offsetZ) {
                [unroll]
                for (int offsetY = 0; offsetY < 3; ++offsetY) {
                    [unroll]
                    for (int offsetX = 0; offsetX < 3; ++offsetX) {
                        const float splineWeight = weights[offsetX].x * weights[offsetY].y * weights[offsetZ].z;
                        const uint3 nodeCoordinate = uint3(uint(baseCell.x + offsetX), uint(baseCell.y + offsetY),
                                                           uint(baseCell.z + offsetZ));
                        const float4 nodeValue = loadGridVelocityVorticity(computeParticleGridLinearIndex(nodeCoordinate));
                        velocitySum += nodeValue.xyz * splineWeight;
                        gatheredDensityProxy += nodeValue.w * splineWeight;
                        const float3 nodeOffset = float3(float(offsetX - 1), float(offsetY - 1), float(offsetZ - 1));
                        curlVelocityEstimate += cross(nodeOffset, nodeValue.xyz) * splineWeight;
                        weightSum += splineWeight;
                    }
                }
            }
            if (weightSum > 1.0e-4) {
                gatheredGridVelocity = velocitySum / weightSum;
            }
        }

        // 100% Data-driven Arrhenius + Bingham-Papanastasiou rheology damping interpolated continuously between
        // catalog endpoints (both endpoints equal override row when materialOverrideActive > 0.5). Zero material branches.
        const float referenceViscosity = max(particle.thermalAndRheologyState.y, 1.0e-6);
        const float yieldStrengthPascals = max(particle.thermalAndRheologyState.z, 0.0);
        const float temperatureKelvin = max(particle.thermalAndRheologyState.x, 180.0);
        const float logBaselineViscosity = log(max(simulationUniforms.defaultMaterialRheologyParameters.x, 1.0e-6));
        const float logMeltViscosity = log(max(simulationUniforms.meltMaterialRheologyParameters.x, 1.0e-6));
        const float logViscositySpan = logMeltViscosity - logBaselineViscosity;
        const float catalogMeltWeight =
            abs(logViscositySpan) > 1.0e-3
                ? saturate((log(referenceViscosity) - logBaselineViscosity) / logViscositySpan)
                : 0.0;
        const float solidusKelvin = lerp(simulationUniforms.materialOverrideThermalParameters.w,
                                         simulationUniforms.meltMaterialThermalAndArrheniusParameters.w,
                                         catalogMeltWeight);
        const float liquidusKelvin = max(lerp(simulationUniforms.materialOverrideArrheniusParameters.y,
                                              simulationUniforms.meltMaterialThermalAndArrheniusParameters.y,
                                              catalogMeltWeight),
                                         solidusKelvin);
        const float referenceTemperatureKelvin = max(lerp(simulationUniforms.materialOverrideArrheniusParameters.z,
                                                          simulationUniforms.meltMaterialThermalAndArrheniusParameters.z,
                                                          catalogMeltWeight),
                                                     50.0);
        const float activationKelvin = max(lerp(simulationUniforms.materialOverrideArrheniusParameters.x,
                                                simulationUniforms.meltMaterialThermalAndArrheniusParameters.x,
                                                catalogMeltWeight),
                                           0.0);
        const float coolingRate = max(lerp(simulationUniforms.materialOverrideThermalParameters.z,
                                           simulationUniforms.materialOverrideArrheniusParameters.w, catalogMeltWeight),
                                      0.0);
        const float arrheniusViscosity = evaluateUniformArrheniusViscosity(
            referenceViscosity, temperatureKelvin, referenceTemperatureKelvin, activationKelvin, solidusKelvin,
            liquidusKelvin);
        const float strainRate = max(length(gatheredGridVelocity - velocityMetersPerSecond) / max(particleRadiusMeters, 0.1), 1.0e-3);
        const float effectiveViscosity =
            evaluateUniformBinghamEffectiveViscosity(arrheniusViscosity, yieldStrengthPascals, strainRate);
        const float kinematicViscosity = effectiveViscosity / densityKilogramsPerCubicMeter;

        // XSPH velocity blending + Macklin & Muller (2013) vorticity confinement scaled inversely by viscosity.
        const float viscousVelocityBlend = saturate(0.08 + 0.72 * smoothstep(1.0e-3, 1.0, kinematicViscosity));
        velocityMetersPerSecond = lerp(velocityMetersPerSecond + float3(0.0, -gravity * stepDeltaSeconds, 0.0),
                                       gatheredGridVelocity, saturate(0.65 + 0.35 * viscousVelocityBlend));
        const float vorticityMagnitude = length(curlVelocityEstimate);
        const float vorticityGain = 0.045 / (1.0 + kinematicViscosity * 25.0);
        if (vorticityMagnitude > 1.0e-4) {
            velocityMetersPerSecond +=
                cross(curlVelocityEstimate / vorticityMagnitude, float3(0.0, 1.0, 0.0)) *
                min(vorticityMagnitude * vorticityGain * stepDeltaSeconds, 0.65);
        }

        // Viscous internal drag + Bingham yield arrest when shear stress drops below yieldStrengthPascals.
        const float viscousDragFactor =
            exp(-clamp(kinematicViscosity * 3.5 * stepDeltaSeconds / max(particleRadiusMeters * particleRadiusMeters, 0.04),
                       0.0, 8.0));
        velocityMetersPerSecond *= viscousDragFactor;

        positionMeters += velocityMetersPerSecond * stepDeltaSeconds;

        // Exact 1-step Band A Sparse 3D SDF collision (#708) with bounce, wall friction, and splash vorticity generation.
        float3 collisionNormalUnit = float3(0.0, 1.0, 0.0);
        const float signedDistanceMeters =
            evaluateParticleCollisionSignedDistanceMeters(positionMeters, collisionNormalUnit);
        float updatedVorticityAeration =
            saturate(particle.dynamicsTurbidityAgeAndOpacity.x * exp(-stepDeltaSeconds * 0.5) +
                     saturate(vorticityMagnitude * 0.08) * stepDeltaSeconds);
        if (signedDistanceMeters < particleRadiusMeters) {
            positionMeters += collisionNormalUnit * (particleRadiusMeters - signedDistanceMeters);
            const float normalVelocity = dot(velocityMetersPerSecond, collisionNormalUnit);
            if (normalVelocity < 0.0) {
                const float3 tangentialVelocity = velocityMetersPerSecond - collisionNormalUnit * normalVelocity;
                const float restitution = lerp(0.22, 0.0, saturate(smoothstep(0.005, 0.5, kinematicViscosity)));
                const float tangentialFriction = lerp(0.88, 0.30, saturate(smoothstep(0.002, 0.5, kinematicViscosity)));
                velocityMetersPerSecond =
                    tangentialVelocity * tangentialFriction - collisionNormalUnit * (normalVelocity * restitution);
                // Bingham yield arrest on gentle rock slopes when gravitational shear < yieldStrengthPascals.
                const float slopeSine = sqrt(max(1.0 - collisionNormalUnit.y * collisionNormalUnit.y, 0.0));
                const float particleShearStressPascals =
                    densityKilogramsPerCubicMeter * gravity * (2.0 * particleRadiusMeters) * slopeSine;
                const float mobilization =
                    evaluateUniformBinghamMobilizationFactor(particleShearStressPascals, yieldStrengthPascals);
                velocityMetersPerSecond *= lerp(0.20, 1.0, mobilization);
                updatedVorticityAeration =
                    saturate(updatedVorticityAeration + saturate(-normalVelocity * 0.14) * (1.0 - smoothstep(0.05, 1.0, kinematicViscosity)));
            }
        }

        // Continuous radiative cooling for heated 3D particles.
        float updatedTemperatureKelvin = temperatureKelvin;
        const float ambientTemperatureKelvin = max(simulationUniforms.timingGravityAndAmbientTemperature.w, 180.0);
        if (coolingRate > 1.0e-6 && updatedTemperatureKelvin > ambientTemperatureKelvin) {
            const float normalizedExcess = saturate((updatedTemperatureKelvin - ambientTemperatureKelvin) / 1000.0);
            updatedTemperatureKelvin = max(
                updatedTemperatureKelvin -
                    coolingRate * (1.0 + 3.0 * normalizedExcess * normalizedExcess) *
                        (updatedTemperatureKelvin - ambientTemperatureKelvin) * stepDeltaSeconds,
                ambientTemperatureKelvin);
        }

        const float updatedAgeSeconds = particle.dynamicsTurbidityAgeAndOpacity.z + stepDeltaSeconds;

        // Conservative 3D -> 2D plunge-pool re-absorption back into Ring 0 when particle settles onto 2D fluid surface.
        const float4 ringZero = simulationUniforms.currentRingOriginsSpacingAndReset[0];
        const float ringZeroSpacingMeters = max(ringZero.z, 0.25);
        const float2 ringZeroCellCoordinate = (positionMeters.xz - ringZero.xy) / ringZeroSpacingMeters;
        const bool insideRingZero =
            ringZeroCellCoordinate.x >= 2.0 &&
            ringZeroCellCoordinate.x < float(unifiedFluidShallowWaterRingCellsPerSide - 2u) &&
            ringZeroCellCoordinate.y >= 2.0 &&
            ringZeroCellCoordinate.y < float(unifiedFluidShallowWaterRingCellsPerSide - 2u);
        const float2 observerHorizontalDelta = positionMeters.xz - simulationUniforms.observerChartAndActiveRadiusMeters.xz;
        const float activeRadiusMeters = max(simulationUniforms.observerChartAndActiveRadiusMeters.w, 8.0);
        const bool outsideActiveBubble =
            dot(observerHorizontalDelta, observerHorizontalDelta) > (activeRadiusMeters * activeRadiusMeters * 1.15);

        bool absorbedIntoTwoDimensionalLayer = false;
        if (insideRingZero && (updatedAgeSeconds > 0.35 || outsideActiveBubble)) {
            const uint cellX = uint(floor(ringZeroCellCoordinate.x));
            const uint cellZ = uint(floor(ringZeroCellCoordinate.y));
            const float4 ringState = shallowWaterStateTexture.Load(int3(int(cellX), int(cellZ), 0));
            const float4 ringBed = shallowWaterBedAndTurbidityTexture.Load(int3(int(cellX), int(cellZ), 0));
            const float ringSurfaceElevation = ringBed.x + max(ringState.x, 0.0);
            const bool settledOntoPool =
                (ringState.x > 0.05) && (positionMeters.y <= ringSurfaceElevation + particleRadiusMeters * 1.2) &&
                (velocityMetersPerSecond.y <= 0.8) && (kinematicViscosity < 0.05);
            if (settledOntoPool || outsideActiveBubble) {
                const float returnedDepthMeters =
                    particleVolumeCubicMeters / (ringZeroSpacingMeters * ringZeroSpacingMeters);
                const int addedFixedPoint = int(round(returnedDepthMeters * unifiedFluidMassExchangeFixedPointScale));
                const uint linearCellIndex = cellZ * unifiedFluidShallowWaterRingCellsPerSide + cellX;
                InterlockedAdd(shallowWaterMassExchangeBuffer[linearCellIndex], addedFixedPoint);
                InterlockedAdd(simulationCountersBuffer[7u], 1u);
                particle.positionChartAndMassKilograms.w = 0.0;
                particlePoolBuffer[particleIndex] = particle;
                absorbedIntoTwoDimensionalLayer = true;
            }
        }
        if (absorbedIntoTwoDimensionalLayer) {
            return;
        }
        if (updatedAgeSeconds > 18.0 || outsideActiveBubble) {
            particle.positionChartAndMassKilograms.w = 0.0;
            particlePoolBuffer[particleIndex] = particle;
            return;
        }

        particle.positionChartAndMassKilograms.xyz = positionMeters;
        particle.velocityChartAndRadiusMeters.xyz = velocityMetersPerSecond;
        particle.thermalAndRheologyState.x = updatedTemperatureKelvin;
        particle.dynamicsTurbidityAgeAndOpacity.x = updatedVorticityAeration;
        particle.dynamicsTurbidityAgeAndOpacity.z = updatedAgeSeconds;
        particlePoolBuffer[particleIndex] = particle;
    }

    // Compact active particle into GPU indirect draw list for Layer C Narrow-Range Surface splatting.
    uint compactSlot = 0u;
    InterlockedAdd(simulationCountersBuffer[1u], 1u, compactSlot);
    if (compactSlot < unifiedFluidParticleCapacity) {
        activeParticleIndicesBuffer[compactSlot] = particleIndex;
    }
    InterlockedAdd(simulationCountersBuffer[5u], 1u);
    const uint volumeFixed = uint(clamp(particleVolumeCubicMeters * 100.0, 1.0, 1.0e5));
    InterlockedAdd(simulationCountersBuffer[9u], volumeFixed);
}
