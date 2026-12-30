// Pass 1 (One-time Specimen Volume Bake): bakes production 5-pass VolumeStack landform SDFs, prismatic column
// clusters (fast slab-cached fan warp), OR heavy procedural primitives into a 192^3 R16_FLOAT texture once per
// specimen switch or R hot-reload so every interactive frame sphere-traces hardware-trilinear Sampler3D at 60-200+ FPS.

#include "CatalogTurntableLandforms.slang"
#include "CatalogTurntablePrimitives.slang"

#ifdef DERIVEAN_DXIL
VolumeStackStratigraphyBuffer stratigraphyRecords : register(t0, space0);
WTexture3D<float> specimenVolumeTexture : register(u0, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
VolumeStackStratigraphyBuffer stratigraphyRecords;
WTexture3D<float> specimenVolumeTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= catalogSpecimenVolumeDimension || threadIdentifier.y >= catalogSpecimenVolumeDimension) {
        return;
    }
    const uint sliceStartY = threadIdentifier.z * catalogSpecimenVolumeSliceStride;
    if (sliceStartY >= catalogSpecimenVolumeDimension) {
        return;
    }
    const uint sliceEndY = min(sliceStartY + catalogSpecimenVolumeSliceStride, catalogSpecimenVolumeDimension);

    float3 volumeMinimumMeters;
    float3 volumeMaximumMeters;
    computeCatalogVolumeBoundsMeters(frameUniforms, volumeMinimumMeters, volumeMaximumMeters);
    const float3 volumeSpanMeters = volumeMaximumMeters - volumeMinimumMeters;
    const float inverseMaximumIndex = 1.0 / float(catalogSpecimenVolumeDimension - 1u);
    const float pointX = volumeMinimumMeters.x + (float(threadIdentifier.x) * inverseMaximumIndex) * volumeSpanMeters.x;
    const float pointZ = volumeMinimumMeters.z + (float(threadIdentifier.y) * inverseMaximumIndex) * volumeSpanMeters.z;

    const uint volumeMode = frameUniforms.specimenConfiguration.w;
    if (volumeMode == catalogVolumeModeBakedPrimitive) {
        [loop]
        for (uint voxelY = sliceStartY; voxelY < sliceEndY; ++voxelY) {
            const float pointY = volumeMinimumMeters.y + (float(voxelY) * inverseMaximumIndex) * volumeSpanMeters.y;
            const float signedDistanceMeters =
                evaluateCatalogPrimitiveSpecimen(frameUniforms, geologicalUniforms, float3(pointX, pointY, pointZ))
                    .signedDistanceMeters;
            specimenVolumeTexture.Store(uint3(threadIdentifier.x, voxelY, threadIdentifier.y),
                                        clamp(signedDistanceMeters, -32.0, 32.0));
        }
        return;
    }

    const CatalogLandformMacroSample macroSample =
        evaluateCatalogLandformMacroHeight(frameUniforms.specimenConfiguration.x, float2(pointX, pointZ));

    if (volumeMode == catalogVolumeModePrismaticColumns) {
        const GpuColumnContextCell localContext = buildLocalLandformColumnContext(
            geologicalUniforms.columnContext, macroSample, catalogSpecimenPrismaticColumnCluster);
        const float slopeGradient = max(localContext.elevationAndWater.w, 0.0);
        const float inverseSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
        const float slabCenterY =
            volumeMinimumMeters.y + (float(sliceStartY + sliceEndY) * 0.5 * inverseMaximumIndex) * volumeSpanMeters.y;
        const float3 slabOriginMeters = float3(pointX, slabCenterY, pointZ);
        const ColumnarCoolingFanWarpCache fanWarpCache = evaluateColumnarCoolingFanWarpCache(
            geologicalUniforms.grid, slabOriginMeters, geologicalUniforms.recipe);
        const float activeWeight = saturate(geologicalUniforms.recipe.pass4ColumnarCooling.x) *
                                   saturate(localContext.gatesAndExposure.z) *
                                   (1.0 - saturate(localContext.macroCoupling.x));
        const float3 boxCenter = frameUniforms.specimenCenterOffsetAndBaseElevation.xyz;
        const float3 boxHalfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;

        [loop]
        for (uint voxelY = sliceStartY; voxelY < sliceEndY; ++voxelY) {
            const float pointY = volumeMinimumMeters.y + (float(voxelY) * inverseMaximumIndex) * volumeSpanMeters.y;
            const float3 samplePoint = float3(pointX, pointY, pointZ);
            const float baseDistance = (pointY - macroSample.solidBedElevationMeters) * inverseSlopeMagnitude;
            float sculptedDistance = baseDistance;
            if (abs(baseDistance) <= 10.5) {
                float unusedCrevice = 0.0;
                float unusedExposed = 0.0;
                float unusedAlbedo = 1.0;
                float unusedTint = 0.0;
                sculptedDistance = evaluateColumnarCoolingJoints3D(
                    geologicalUniforms.grid, samplePoint, baseDistance, localContext, geologicalUniforms.recipe,
                    fanWarpCache, samplePoint - slabOriginMeters, macroSample.terrainGradientHorizontal, activeWeight,
                    unusedCrevice, unusedExposed, unusedAlbedo, unusedTint);
            }
            const float cutoutBox = evaluateRoundedBoxSignedDistanceMeters(samplePoint - boxCenter, boxHalfExtents, 0.05);
            const float finalDistance = polynomialSmoothMax(sculptedDistance, cutoutBox, 0.025);
            specimenVolumeTexture.Store(uint3(threadIdentifier.x, voxelY, threadIdentifier.y),
                                        clamp(finalDistance, -32.0, 32.0));
        }
        return;
    }

    const float bakeFilterWidthMeters = computeCatalogVolumeFilterWidthMeters(frameUniforms);
    [loop]
    for (uint voxelY = sliceStartY; voxelY < sliceEndY; ++voxelY) {
        const float pointY = volumeMinimumMeters.y + (float(voxelY) * inverseMaximumIndex) * volumeSpanMeters.y;
        const float signedDistanceMeters = evaluateCatalogLandformSignedDistanceMeters(
            frameUniforms, geologicalUniforms, stratigraphyRecords, macroSample, float3(pointX, pointY, pointZ),
            bakeFilterWidthMeters);
        specimenVolumeTexture.Store(uint3(threadIdentifier.x, voxelY, threadIdentifier.y),
                                    clamp(signedDistanceMeters, -32.0, 32.0));
    }
}
