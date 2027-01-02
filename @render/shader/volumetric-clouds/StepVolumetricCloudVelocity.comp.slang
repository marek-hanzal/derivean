// Pass 1 of the toroidal 3D GPU volumetric cloud fluid grid (96x96x16 RGBA16F velocity + vorticity):
// dispatches one thread per 2D (x, y) column and loops across all 16 vertical slices so terrain height & slope
// clipmap lookups are hoisted once per column (16x fewer texture fetches), combining synoptic wind shear,
// semi-Lagrangian momentum self-advection (Stam 1999), mountain potential-flow slip deflection & orographic lift,
// and up to 8 interactive 3D velocity, vorticity, and thermal buoyancy impulses.
// References: Stam (1999); Schneider (2017, 2023 Nubis) (docs/credits.md).
#include "volumetric-clouds/VolumetricCloudAdvectionShared.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half4> previousVelocityVolume : register(t0, space0) : register(s0, space0);
Sampler2DArray heightEmissionClipmap : register(t1, space0) : register(s1, space0);
RWTexture3D<float4> velocityVolumeOutput : register(u0, space1);
ConstantBuffer<VolumetricCloudAdvectionStepUniforms> stepUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<VolumetricCloudAdvectionStepUniforms> stepUniforms;
Sampler3D<half4> previousVelocityVolume;
Sampler2DArray heightEmissionClipmap;
RWTexture3D<float4> velocityVolumeOutput;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= volumetricCloudVelocityGridWidthVoxels ||
        threadIdentifier.y >= volumetricCloudVelocityGridDepthVoxels) {
        return;
    }

    const VolumetricCloudColumnFrame columnFrame = buildVolumetricCloudColumnFrame(
        stepUniforms, threadIdentifier.xy, volumetricCloudVelocityGridWidthVoxels, volumetricCloudVelocityGridDepthVoxels
    );
    const float2 previousNormalizedHorizontal =
        (columnFrame.voxelChartEastSouth - columnFrame.previousOrigin) * volumetricCloudGridInverseHorizontalExtent;
    const bool insidePreviousHorizontalDomain =
        all(previousNormalizedHorizontal >= float2(0.01, 0.01)) &&
        all(previousNormalizedHorizontal <= float2(0.99, 0.99));
    const float relaxationRate = 1.0 - exp(-columnFrame.stepDeltaSeconds * 0.45);
    const float vorticityDecay = exp(-columnFrame.stepDeltaSeconds * 0.35);

    // Hoist terrain height and gradient lookup once per 2D column across all 16 vertical slices.
    float terrainElevationMeters = -1.0e5;
    float2 terrainSlope = float2(0.0, 0.0);
    float3 terrainNormal = float3(0.0, 1.0, 0.0);
    bool hasTerrainColumn = false;
    if (stepUniforms.impulseCountClipmapTimeAndRadius.y > 0.5) {
        hasTerrainColumn = sampleAdvectionTerrainElevationAndSlope(
            heightEmissionClipmap, stepUniforms.surfaceClipmap, columnFrame.voxelChartEastSouth, 256.0,
            terrainElevationMeters, terrainSlope
        );
        if (hasTerrainColumn) {
            terrainNormal = normalize(float3(-terrainSlope.x, 1.0, -terrainSlope.y));
        }
    }

    const float inverseSliceCount = 1.0 / float(volumetricCloudVelocityGridHeightVoxels);
    for (uint sliceZ = 0u; sliceZ < volumetricCloudVelocityGridHeightVoxels; ++sliceZ) {
        const float normalizedZ = (float(sliceZ) + 0.5) * inverseSliceCount;
        const float voxelAltitudeMeters = columnFrame.baseAltitudeMeters + normalizedZ * columnFrame.verticalExtentMeters;

        const float altitudeShearFactor = 0.72 + 0.65 * normalizedZ;
        const float3 baseSynopticWind = float3(
            stepUniforms.ambientWindAndBootstrapFlag.x * altitudeShearFactor,
            stepUniforms.ambientWindAndBootstrapFlag.y,
            stepUniforms.ambientWindAndBootstrapFlag.z * altitudeShearFactor
        );

        float3 velocityMetersPerSecond = baseSynopticWind;
        float vorticityScalar = 0.0;
        if (!columnFrame.bootstrapGrid && insidePreviousHorizontalDomain) {
            const float previousNormalizedZ =
                (voxelAltitudeMeters - columnFrame.previousBaseAltitude) * columnFrame.inverseVerticalExtent;
            if (previousNormalizedZ >= 0.0 && previousNormalizedZ <= 1.0) {
                const float3 previousNormalizedCoordinate = float3(previousNormalizedHorizontal, previousNormalizedZ);
                const float4 sampledPrevious =
                    float4(previousVelocityVolume.SampleLevel(previousNormalizedCoordinate, 0.0));
                const float2 backtracedChart =
                    columnFrame.voxelChartEastSouth - sampledPrevious.xz * columnFrame.stepDeltaSeconds;
                const float backtracedAltitude = voxelAltitudeMeters - sampledPrevious.y * columnFrame.stepDeltaSeconds;
                const float3 backtracedCoordinate = saturate(float3(
                    (backtracedChart - columnFrame.previousOrigin) * volumetricCloudGridInverseHorizontalExtent,
                    (backtracedAltitude - columnFrame.previousBaseAltitude) * columnFrame.inverseVerticalExtent
                ));
                const float4 advectedVelocity = float4(previousVelocityVolume.SampleLevel(backtracedCoordinate, 0.0));
                velocityMetersPerSecond = lerp(advectedVelocity.xyz, baseSynopticWind, relaxationRate);
                vorticityScalar = advectedVelocity.w * vorticityDecay;
            }
        }

        if (hasTerrainColumn) {
            const float clearanceMeters = voxelAltitudeMeters - terrainElevationMeters;
            const float boundaryLayerWeight = exp(-max(clearanceMeters, 0.0) / 720.0);
            const float normalVelocity = dot(velocityMetersPerSecond, terrainNormal);
            if (normalVelocity < 0.0) {
                velocityMetersPerSecond -= terrainNormal * (normalVelocity * saturate(boundaryLayerWeight * 1.15));
            }
            const float orographicVerticalLift =
                clamp(dot(velocityMetersPerSecond.xz, terrainSlope), -24.0, 24.0) * boundaryLayerWeight;
            velocityMetersPerSecond.y =
                lerp(velocityMetersPerSecond.y, orographicVerticalLift, boundaryLayerWeight * 0.65);
            velocityMetersPerSecond *= smoothstep(-80.0, 40.0, clearanceMeters);
        }

        const float3 voxelPositionMeters =
            float3(columnFrame.voxelChartEastSouth.x, voxelAltitudeMeters, columnFrame.voxelChartEastSouth.y);
        for (uint impulseIndex = 0u; impulseIndex < columnFrame.activeImpulseCount; ++impulseIndex) {
            float3 deltaMeters = float3(0.0, 0.0, 0.0);
            float radiusMeters = 10.0;
            const float gaussianWeight = evaluateCloudImpulseGaussianWeight(
                voxelPositionMeters, stepUniforms.impulseChartPositionAndRadius[impulseIndex], deltaMeters, radiusMeters
            );
            if (gaussianWeight > 0.0) {
                const float4 velocityAndVorticity = stepUniforms.impulseVelocityAndVorticity[impulseIndex];
                const float4 moistureAndBuoyancy = stepUniforms.impulseMoistureAndBuoyancy[impulseIndex];
                const float horizontalDistance = max(length(deltaMeters.xz), 1.0);
                const float3 swirlTangent =
                    float3(-deltaMeters.z / horizontalDistance, 0.0, deltaMeters.x / horizontalDistance);
                const float swirlSpeed =
                    velocityAndVorticity.w * min(horizontalDistance, radiusMeters) * 0.55 * gaussianWeight;
                velocityMetersPerSecond +=
                    (velocityAndVorticity.xyz + float3(0.0, moistureAndBuoyancy.y, 0.0)) * gaussianWeight +
                    swirlTangent * swirlSpeed;
                vorticityScalar += abs(velocityAndVorticity.w) * gaussianWeight;
            }
        }

        velocityMetersPerSecond = clamp(velocityMetersPerSecond, float3(-95.0, -40.0, -95.0), float3(95.0, 55.0, 95.0));
        velocityVolumeOutput[uint3(threadIdentifier.xy, sliceZ)] =
            float4(velocityMetersPerSecond, clamp(vorticityScalar, 0.0, 32.0));
    }
}
