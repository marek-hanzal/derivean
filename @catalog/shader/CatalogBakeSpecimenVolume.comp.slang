// Pass 1 (One-time Specimen Volume Bake): bakes production 5-pass VolumeStack landform SDFs, prismatic column
// clusters (fast slab-cached fan warp), OR procedural primitives into a 192^3 R16_FLOAT texture once per specimen
// switch or R hot-reload so every interactive frame sphere-traces hardware-trilinear Sampler3D at 60-200+ FPS.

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
        // Hybrid Archetype SDF Substrate: bake the smooth recessed underlying basalt massif core cleanly inside the
        // cluster footprint so zero 12.5 cm SDF voxels ever poke through sharp procedural GPU prismatic column faces
        // or 2-4 cm cooling joints while grounding the interior core solidly onto the studio turntable plinth.
        const float slopeGradient = max(macroSample.slopeGradient, 0.0);
        const float inverseSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
        const float2 shifted = float2(pointX, pointZ) - float2(-0.55, -0.35);
        const float coreRadialDistance = length(float2(shifted.x / 9.2, shifted.y / 8.7)) - 1.0;
        const float coreLateralMeters = coreRadialDistance * 8.7;
        const float recessedBedElevationMeters = macroSample.solidBedElevationMeters - 1.45;

        [loop]
        for (uint voxelY = sliceStartY; voxelY < sliceEndY; ++voxelY) {
            const float pointY = volumeMinimumMeters.y + (float(voxelY) * inverseMaximumIndex) * volumeSpanMeters.y;
            const float baseDistance = (pointY - recessedBedElevationMeters) * inverseSlopeMagnitude;
            const float finalDistance = polynomialSmoothMax(max(baseDistance, -pointY), coreLateralMeters, 0.25);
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
