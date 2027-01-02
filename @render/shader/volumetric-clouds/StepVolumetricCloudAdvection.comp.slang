// Pass 2 of the toroidal 3D GPU volumetric cloud advection grid (192x192x32 R16G16_FLOAT = 4.5 MiB ping-pong):
// dispatches one thread per 2D (x, y) column and loops across all 32 vertical slices so terrain height & slope
// clipmap lookups are hoisted once per column (32x fewer clipmap fetches), driving semi-Lagrangian advection (Stam
// 1999), windward orographic condensation, leeward Foehn drying, hard zero-rock-clipping clearance, and impulses.
// References: Stam (1999); Schneider (2017, 2023 Nubis) (docs/credits.md).
#include "volumetric-clouds/VolumetricCloudAdvectionShared.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half2> previousDensityVolume : register(t0, space0) : register(s0, space0);
Sampler3D<half4> currentVelocityVolume : register(t1, space0) : register(s1, space0);
Sampler2DArray heightEmissionClipmap : register(t2, space0) : register(s2, space0);
RWTexture3D<float2> densityVolumeOutput : register(u0, space1);
ConstantBuffer<VolumetricCloudAdvectionStepUniforms> stepUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<VolumetricCloudAdvectionStepUniforms> stepUniforms;
Sampler3D<half2> previousDensityVolume;
Sampler3D<half4> currentVelocityVolume;
Sampler2DArray heightEmissionClipmap;
RWTexture3D<float2> densityVolumeOutput;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= volumetricCloudDensityGridWidthVoxels ||
        threadIdentifier.y >= volumetricCloudDensityGridDepthVoxels) {
        return;
    }

    const VolumetricCloudColumnFrame columnFrame = buildVolumetricCloudColumnFrame(
        stepUniforms, threadIdentifier.xy, volumetricCloudDensityGridWidthVoxels, volumetricCloudDensityGridDepthVoxels
    );
    const float cloudBaseAltitudeMeters = stepUniforms.cloudDeckAndMoistureParameters.x;
    const float inverseCloudThickness = 1.0 / max(stepUniforms.cloudDeckAndMoistureParameters.y, 100.0);
    const float cloudCoverage = saturate(stepUniforms.cloudDeckAndMoistureParameters.z);
    const float orographicMoistureSupply = saturate(stepUniforms.cloudDeckAndMoistureParameters.w);
    const float orographicDriveScale = orographicMoistureSupply * smoothstep(0.05, 0.45, cloudCoverage);
    const float condensationRate = columnFrame.bootstrapGrid ? 0.85 : saturate(columnFrame.stepDeltaSeconds * 1.45);
    const float foehnRate = columnFrame.bootstrapGrid ? 1.5 : (columnFrame.stepDeltaSeconds * 2.4);
    const float densityDissipationFactor = exp(-columnFrame.stepDeltaSeconds * 0.14);
    const float updraftDissipationFactor = exp(-columnFrame.stepDeltaSeconds * 0.25);
    const float impulseStepScale = columnFrame.bootstrapGrid ? 1.0 : saturate(columnFrame.stepDeltaSeconds * 3.5 + 0.25);

    // Hoist terrain elevation, slope, and ridge elevation weight once per 2D column across all 32 vertical slices.
    float terrainElevationMeters = -1.0e5;
    float2 terrainSlope = float2(0.0, 0.0);
    float terrainSlopeMagnitude = 0.0;
    float columnRidgeBaseWeight = 0.0;
    bool hasTerrainColumn = false;
    if (stepUniforms.impulseCountClipmapTimeAndRadius.y > 0.5) {
        hasTerrainColumn = sampleAdvectionTerrainElevationAndSlope(
            heightEmissionClipmap, stepUniforms.surfaceClipmap, columnFrame.voxelChartEastSouth, 160.0,
            terrainElevationMeters, terrainSlope
        );
        if (hasTerrainColumn) {
            terrainSlopeMagnitude = length(terrainSlope);
            columnRidgeBaseWeight = smoothstep(
                max(cloudBaseAltitudeMeters * 0.35, 60.0), max(cloudBaseAltitudeMeters * 1.05, 160.0),
                terrainElevationMeters
            );
        }
    }

    const float inverseSliceCount = 1.0 / float(volumetricCloudDensityGridHeightVoxels);
    for (uint sliceZ = 0u; sliceZ < volumetricCloudDensityGridHeightVoxels; ++sliceZ) {
        const float normalizedZ = (float(sliceZ) + 0.5) * inverseSliceCount;
        const float3 normalizedPosition = float3(columnFrame.normalizedHorizontalPosition, normalizedZ);
        const float voxelAltitudeMeters = columnFrame.baseAltitudeMeters + normalizedZ * columnFrame.verticalExtentMeters;

        const float3 localVelocityMetersPerSecond = float3(currentVelocityVolume.SampleLevel(normalizedPosition, 0.0).xyz);

        float advectedDensity = 0.0;
        float advectedUpdraftSignal = 0.0;
        if (!columnFrame.bootstrapGrid) {
            const float2 midpointChart =
                columnFrame.voxelChartEastSouth - 0.5 * localVelocityMetersPerSecond.xz * columnFrame.stepDeltaSeconds;
            const float midpointAltitude =
                voxelAltitudeMeters - 0.5 * localVelocityMetersPerSecond.y * columnFrame.stepDeltaSeconds;
            const float3 midpointNormalized = saturate(float3(
                (midpointChart - columnFrame.gridOriginChart) * volumetricCloudGridInverseHorizontalExtent,
                (midpointAltitude - columnFrame.baseAltitudeMeters) * columnFrame.inverseVerticalExtent
            ));
            const float3 midpointVelocity = float3(currentVelocityVolume.SampleLevel(midpointNormalized, 0.0).xyz);
            const float2 sourceChart = columnFrame.voxelChartEastSouth - midpointVelocity.xz * columnFrame.stepDeltaSeconds;
            const float sourceAltitude = voxelAltitudeMeters - midpointVelocity.y * columnFrame.stepDeltaSeconds;
            const float3 previousNormalizedCoordinate = float3(
                (sourceChart - columnFrame.previousOrigin) * volumetricCloudGridInverseHorizontalExtent,
                (sourceAltitude - columnFrame.previousBaseAltitude) * columnFrame.inverseVerticalExtent
            );
            const bool insidePreviousDomain =
                all(previousNormalizedCoordinate >= float3(0.005, 0.005, 0.0)) &&
                all(previousNormalizedCoordinate <= float3(0.995, 0.995, 1.0));
            if (insidePreviousDomain) {
                const float2 sampledPrevious =
                    float2(previousDensityVolume.SampleLevel(previousNormalizedCoordinate, 0.0));
                advectedDensity = sampledPrevious.x * densityDissipationFactor;
                advectedUpdraftSignal = sampledPrevious.y * updraftDissipationFactor;
            }
        }

        float terrainClearanceMask = 1.0;
        if (hasTerrainColumn) {
            const float clearanceMeters = voxelAltitudeMeters - terrainElevationMeters;
            terrainClearanceMask = smoothstep(-20.0, 65.0, clearanceMeters);
            if (terrainClearanceMask > 1.0e-4 && terrainSlopeMagnitude > 0.12 && columnRidgeBaseWeight > 1.0e-4) {
                const float windwardLiftMetersPerSecond = dot(localVelocityMetersPerSecond.xz, terrainSlope);
                const float ridgeElevationWeight = columnRidgeBaseWeight *
                    smoothstep(35.0, 140.0, clearanceMeters) * (1.0 - smoothstep(260.0, 680.0, clearanceMeters));
                if (windwardLiftMetersPerSecond > 1.6) {
                    const float condensationDrive =
                        saturate((windwardLiftMetersPerSecond - 1.6) / 7.5) * ridgeElevationWeight * orographicDriveScale;
                    const float naturalOrographicTarget = min(advectedDensity + condensationDrive * condensationRate * 0.45, 0.55);
                    advectedDensity = max(advectedDensity, naturalOrographicTarget);
                    advectedUpdraftSignal = clamp(advectedUpdraftSignal + condensationDrive * 0.45, -1.0, 1.0);
                } else if (windwardLiftMetersPerSecond < -0.6) {
                    const float foehnDrying =
                        saturate((-windwardLiftMetersPerSecond - 0.6) / 5.5) * ridgeElevationWeight;
                    advectedDensity *= exp(-foehnDrying * foehnRate);
                    advectedUpdraftSignal = clamp(advectedUpdraftSignal - foehnDrying * 0.55, -1.0, 1.0);
                }
            }
        }

        const float3 voxelPositionMeters =
            float3(columnFrame.voxelChartEastSouth.x, voxelAltitudeMeters, columnFrame.voxelChartEastSouth.y);
        for (uint impulseIndex = 0u; impulseIndex < columnFrame.activeImpulseCount; ++impulseIndex) {
            float3 unusedDelta = float3(0.0, 0.0, 0.0);
            float unusedRadius = 10.0;
            const float gaussianWeight = evaluateCloudImpulseGaussianWeight(
                voxelPositionMeters, stepUniforms.impulseChartPositionAndRadius[impulseIndex], unusedDelta, unusedRadius
            );
            if (gaussianWeight > 0.0) {
                const float4 moistureAndBuoyancy = stepUniforms.impulseMoistureAndBuoyancy[impulseIndex];
                if (moistureAndBuoyancy.x > 0.0) {
                    advectedDensity =
                        saturate(advectedDensity + moistureAndBuoyancy.x * gaussianWeight * impulseStepScale);
                } else if (moistureAndBuoyancy.x < 0.0) {
                    advectedDensity =
                        max(0.0, advectedDensity + moistureAndBuoyancy.x * gaussianWeight * impulseStepScale);
                    advectedUpdraftSignal =
                        clamp(advectedUpdraftSignal + moistureAndBuoyancy.x * gaussianWeight * 1.4, -1.0, 1.0);
                }
                if (abs(moistureAndBuoyancy.y) > 0.01) {
                    advectedUpdraftSignal =
                        clamp(advectedUpdraftSignal + (moistureAndBuoyancy.y / 25.0) * gaussianWeight, -1.0, 1.0);
                }
            }
        }

        const float normalizedCloudHeight = saturate((voxelAltitudeMeters - cloudBaseAltitudeMeters) * inverseCloudThickness);
        const float deckEnvelope =
            smoothstep(0.0, 0.12, normalizedCloudHeight) * (1.0 - smoothstep(0.88, 1.0, normalizedCloudHeight));
        const float updraftStepScale = columnFrame.bootstrapGrid ? 1.0 : saturate(columnFrame.stepDeltaSeconds * 4.0);
        advectedUpdraftSignal = clamp(
            advectedUpdraftSignal +
                clamp(localVelocityMetersPerSecond.y * 0.025, -0.35, 0.45) * deckEnvelope * updraftStepScale,
            -1.0, 1.0
        );

        advectedDensity *= terrainClearanceMask;
        densityVolumeOutput[uint3(threadIdentifier.xy, sliceZ)] =
            float2(saturate(advectedDensity), clamp(advectedUpdraftSignal, -1.0, 1.0));
    }
}
