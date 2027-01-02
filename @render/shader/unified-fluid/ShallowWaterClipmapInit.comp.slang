// Layer A Pass 1: Initializes and incrementally re-anchors the 3-ring packed 768x256 2D Shallow-Water Clipmap
// directly from authoritative ColumnContextClipmap + LiveMesoSurfaceTilePool bathymetry and data-driven rheology.
// Preserves evolved water state for cells that remain inside the scrolled ring window and initializes newly exposed
// border cells at exact hydrostatic equilibrium (zero spurious boundary waves).
#include "gpu-fluid/GpuFluidClipmapSampling.slang"
#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D previousShallowWaterStateTexture : register(t0, space0) : register(s0, space0);
Sampler2D previousFlowPatchTexture : register(t1, space0) : register(s1, space0);
Sampler2DArray mesoWaterSurfaceArray : register(t2, space0) : register(s2, space0);
ByteAddressBuffer columnContextClipmap : register(t3, space0);
WTexture2D<float4> shallowWaterStateOut : register(u0, space1);
WTexture2D<float4> shallowWaterBedAndTurbidityOut : register(u1, space1);
WTexture2D<float4> shallowWaterRheologyOut : register(u2, space1);
WTexture2D<float4> shallowWaterFlowPatchOut : register(u3, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoUniforms : register(b1, space2);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b2, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<MesoTilePoolUniforms> mesoUniforms;
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
Sampler2D previousShallowWaterStateTexture;
Sampler2D previousFlowPatchTexture;
Sampler2DArray mesoWaterSurfaceArray;
WTexture2D<float4> shallowWaterStateOut;
WTexture2D<float4> shallowWaterBedAndTurbidityOut;
WTexture2D<float4> shallowWaterRheologyOut;
WTexture2D<float4> shallowWaterFlowPatchOut;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= unifiedFluidShallowWaterAtlasWidthCells ||
        threadIdentifier.y >= unifiedFluidShallowWaterAtlasHeightCells) {
        return;
    }

    const uint ringIndex = threadIdentifier.x / unifiedFluidShallowWaterRingCellsPerSide;
    const uint localCellX = threadIdentifier.x % unifiedFluidShallowWaterRingCellsPerSide;
    const uint localCellZ = threadIdentifier.y;
    const float4 currentRing = simulationUniforms.currentRingOriginsSpacingAndReset[ringIndex];
    const float4 previousRing = simulationUniforms.previousRingOriginsSpacingAndValid[ringIndex];
    const float cellSpacingMeters = max(currentRing.z, 0.25);
    const float2 chartPositionMeters =
        currentRing.xy + (float2(float(localCellX), float(localCellZ)) + float2(0.5, 0.5)) * cellSpacingMeters;

    const FluidClipmapCellSample clipmapCell =
        sampleFluidClipmapCell(gridUniforms, columnContextClipmap, chartPositionMeters);
    float solidBedElevationMeters = clipmapCell.solidBedElevationMeters;
    float equilibriumSurfaceElevationMeters = clipmapCell.fluidSurfaceElevationMeters;
    float initialFluidDepthMeters = max(clipmapCell.waterDepthMeters, 0.0);

    // Couple live #683 Meso bathymetry & standing water surface when resident.
    if (mesoUniforms.blendWidthsSpacingAndActive.w > 0.5) {
        const LiveMesoPoolQuadrantWeights mesoWeights =
            evaluateLiveMesoPoolQuadrantWeights(mesoUniforms, chartPositionMeters);
        if (mesoWeights.blendWeight > 1.0e-4) {
            bool hasMesoWater = false;
            const float mesoWaterElevationMeters =
                sampleLiveMesoWaterSurfaceMeters(mesoWaterSurfaceArray, mesoUniforms, chartPositionMeters, hasMesoWater);
            if (hasMesoWater) {
                equilibriumSurfaceElevationMeters =
                    lerp(equilibriumSurfaceElevationMeters, mesoWaterElevationMeters, mesoWeights.blendWeight * 0.5);
                initialFluidDepthMeters =
                    max(initialFluidDepthMeters,
                        max(equilibriumSurfaceElevationMeters - solidBedElevationMeters, 0.0));
            }
        }
    }

    const float presence = saturate(clipmapCell.fluidChannels.w);
    const bool cellHasFluid =
        presence > 0.015 || ((clipmapCell.columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
    if (!cellHasFluid) {
        initialFluidDepthMeters = 0.0;
        equilibriumSurfaceElevationMeters = solidBedElevationMeters;
    }

    const float meltFraction = presence > 1.0e-3 ? saturate(clipmapCell.fluidChannels.x / presence) : 0.0;
    const float temperatureKelvin = max(clipmapCell.fluidTemperatureKelvin, 180.0);
    const float flowSpeedMetersPerSecond = cellHasFluid ? max(clipmapCell.fluidOpticsAndVelocity.w, 0.0) : 0.0;
    const float2 rawFlowDirection = clipmapCell.fluidWaveAndFlow.zw;
    const float directionLength = length(rawFlowDirection);
    const float2 flowDirectionUnit =
        directionLength > 1.0e-4 ? (rawFlowDirection / directionLength) : float2(0.0, 0.0);
    const float2 initialVelocity = flowDirectionUnit * flowSpeedMetersPerSecond;

    // 100% data-driven continuum rheology parameters interpolated continuously between catalog endpoints
    // (when materialOverrideActive > 0.5, both endpoints equal the explicit override row). Zero material branches.
    const float highTemperatureMeltWeight =
        simulationUniforms.materialOverrideThermalParameters.x > 0.5 ? 0.0 : saturate(meltFraction);
    const float4 baselineRheology = simulationUniforms.defaultMaterialRheologyParameters;
    const float4 meltRheology = simulationUniforms.meltMaterialRheologyParameters;
    float referenceViscosityPascalSeconds =
        exp(lerp(log(max(baselineRheology.x, 1.0e-6)), log(max(meltRheology.x, 1.0e-6)), highTemperatureMeltWeight));
    float yieldStrengthPascals = lerp(baselineRheology.y, meltRheology.y, highTemperatureMeltWeight);
    float densityKilogramsPerCubicMeter = lerp(baselineRheology.z, meltRheology.z, highTemperatureMeltWeight);
    float surfaceTensionNewtonsPerMeter = lerp(baselineRheology.w, meltRheology.w, highTemperatureMeltWeight);
    float resolvedTemperatureKelvin =
        simulationUniforms.materialOverrideThermalParameters.x > 0.5
            ? max(simulationUniforms.materialOverrideThermalParameters.y, 180.0)
            : temperatureKelvin;

    const float turbidityEstimate =
        saturate((clipmapCell.fluidOpticsAndVelocity.x - 0.34) * 0.25 + clipmapCell.terrestrialFluidFraction * 0.15);

    // Preserve evolved state when this cell remained inside the previous ring footprint and no reset was requested.
    const bool ringResetRequested = (currentRing.w > 0.5) || (previousRing.w < 0.5);
    bool reprojectedFromPrevious = false;
    float4 resolvedState = float4(initialFluidDepthMeters, initialVelocity.x, initialVelocity.y, resolvedTemperatureKelvin);
    float4 resolvedFlowPatch = float4(0.0, 0.0, 0.0, saturate(clipmapCell.fluidChannels.z));

    if (!ringResetRequested) {
        const float previousSpanMeters = max(previousRing.z, 0.25) * float(unifiedFluidShallowWaterRingCellsPerSide);
        const float2 previousLocalNormalized = (chartPositionMeters - previousRing.xy) / previousSpanMeters;
        const float halfTexel = 0.5 / float(unifiedFluidShallowWaterRingCellsPerSide);
        if (previousLocalNormalized.x >= halfTexel && previousLocalNormalized.x <= (1.0 - halfTexel) &&
            previousLocalNormalized.y >= halfTexel && previousLocalNormalized.y <= (1.0 - halfTexel)) {
            const float previousAtlasHorizontalCoordinate =
                (float(ringIndex) + previousLocalNormalized.x) * (1.0 / float(unifiedFluidShallowWaterRingCount));
            const float2 previousCoordinate = float2(previousAtlasHorizontalCoordinate, previousLocalNormalized.y);
            const float4 sampledPreviousState = previousShallowWaterStateTexture.SampleLevel(previousCoordinate, 0.0);
            const float4 sampledPreviousPatch = previousFlowPatchTexture.SampleLevel(previousCoordinate, 0.0);
            if (all(isfinite(sampledPreviousState)) && all(isfinite(sampledPreviousPatch))) {
                resolvedState = sampledPreviousState;
                resolvedFlowPatch = sampledPreviousPatch;
                reprojectedFromPrevious = true;
            }
        }
    }

    // Apply explicit physical impulse/source fluid depth injections directly into Ring 0 only when time advances.
    const float stepDeltaSeconds = max(simulationUniforms.timingGravityAndAmbientTemperature.x, 0.0);
    if (ringIndex == 0u && stepDeltaSeconds > 1.0e-6 && simulationUniforms.simulationFlagsAndCounts.y > 0u) {
        const uint injectionCount = min(simulationUniforms.simulationFlagsAndCounts.y, 4u);
        for (uint injectionIndex = 0u; injectionIndex < injectionCount; ++injectionIndex) {
            const FluidParticleImpulseInjection injection = simulationUniforms.impulseInjections[injectionIndex];
            const float radiusMeters = injection.centerChartAndRadiusMeters.w;
            if (radiusMeters <= 1.0e-3 || injection.velocityAndVolumeRate.w <= 1.0e-5) {
                continue;
            }
            const float2 deltaHorizontal = chartPositionMeters - injection.centerChartAndRadiusMeters.xz;
            const float distanceSquared = dot(deltaHorizontal, deltaHorizontal);
            if (distanceSquared < radiusMeters * radiusMeters) {
                const float gaussianWeight = exp(-2.5 * distanceSquared / max(radiusMeters * radiusMeters, 1.0e-4));
                const float footprintArea = unifiedFluidPi * radiusMeters * radiusMeters;
                const float addedDepthMeters =
                    (injection.velocityAndVolumeRate.w * stepDeltaSeconds / max(footprintArea, 0.25)) * gaussianWeight;
                const float previousDepth = max(resolvedState.x, 0.0);
                const float newDepth = previousDepth + addedDepthMeters;
                const float blendWeight = addedDepthMeters / max(newDepth, 1.0e-5);
                resolvedState.x = newDepth;
                resolvedState.yz = lerp(resolvedState.yz, injection.velocityAndVolumeRate.xz, blendWeight);
                resolvedState.w = lerp(resolvedState.w, max(injection.thermalAndRheologyParameters.x, 180.0), blendWeight);
                referenceViscosityPascalSeconds =
                    lerp(referenceViscosityPascalSeconds, max(injection.thermalAndRheologyParameters.y, 1.0e-6), blendWeight);
                yieldStrengthPascals =
                    lerp(yieldStrengthPascals, max(injection.thermalAndRheologyParameters.z, 0.0), blendWeight);
                densityKilogramsPerCubicMeter =
                    lerp(densityKilogramsPerCubicMeter, max(injection.thermalAndRheologyParameters.w, 100.0), blendWeight);
                surfaceTensionNewtonsPerMeter =
                    lerp(surfaceTensionNewtonsPerMeter, max(injection.opticalAndEmissionBudget.x, 0.0), blendWeight);
            }
        }
    }

    const uint2 texelCoordinate = uint2(threadIdentifier.x, threadIdentifier.y);
    shallowWaterStateOut.Store(texelCoordinate, resolvedState);
    shallowWaterBedAndTurbidityOut.Store(
        texelCoordinate,
        float4(solidBedElevationMeters, equilibriumSurfaceElevationMeters, turbidityEstimate,
               highTemperatureMeltWeight));
    shallowWaterRheologyOut.Store(
        texelCoordinate,
        float4(log2(max(referenceViscosityPascalSeconds, 1.0e-6)), yieldStrengthPascals,
               densityKilogramsPerCubicMeter * 0.001, surfaceTensionNewtonsPerMeter));
    shallowWaterFlowPatchOut.Store(texelCoordinate, resolvedFlowPatch);
}
