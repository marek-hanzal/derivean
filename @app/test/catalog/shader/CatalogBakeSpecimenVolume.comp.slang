// Pass 1 (One-time Specimen Volume Bake): bakes production 5-pass VolumeStack SDF into a 128^3 R16_FLOAT texture
// once per landform selection (~6 ms) so every interactive turntable frame raymarches at 120-250+ FPS with zero overstep.

#include "CatalogTurntableLandforms.slang"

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
    float3 volumeMinimumMeters;
    float3 volumeMaximumMeters;
    computeCatalogVolumeBoundsMeters(frameUniforms, volumeMinimumMeters, volumeMaximumMeters);
    const float3 volumeSpanMeters = volumeMaximumMeters - volumeMinimumMeters;
    const float inverseMaxIndex = 1.0 / float(catalogSpecimenVolumeDimension - 1u);
    const float pointX = volumeMinimumMeters.x + (float(threadIdentifier.x) * inverseMaxIndex) * volumeSpanMeters.x;
    const float pointZ = volumeMinimumMeters.z + (float(threadIdentifier.y) * inverseMaxIndex) * volumeSpanMeters.z;

    const CatalogLandformMacroSample macroSample =
        evaluateCatalogLandformMacroHeight(frameUniforms.specimenConfiguration.x, float2(pointX, pointZ));
    const float voxelFilterWidthMeters =
        max(volumeSpanMeters.x, max(volumeSpanMeters.y, volumeSpanMeters.z)) * inverseMaxIndex * 0.5;

    [loop]
    for (uint voxelY = 0u; voxelY < catalogSpecimenVolumeDimension; ++voxelY) {
        const float pointY = volumeMinimumMeters.y + (float(voxelY) * inverseMaxIndex) * volumeSpanMeters.y;
        const float signedDistanceMeters = evaluateCatalogLandformSignedDistanceMeters(
            frameUniforms, geologicalUniforms, stratigraphyRecords, macroSample, float3(pointX, pointY, pointZ),
            voxelFilterWidthMeters);
        specimenVolumeTexture.Store(uint3(threadIdentifier.x, voxelY, threadIdentifier.y),
                                    clamp(signedDistanceMeters, -32.0, 32.0));
    }
}
